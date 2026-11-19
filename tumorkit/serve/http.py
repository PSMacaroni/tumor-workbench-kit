"""A small read-only JSON API over the kit's tools (docs/serve.md), standard library only.

    GET  /health                        {"ok": true, "version": ...}
    GET  /patients                      serve.patients
    GET  /tools                         tools.schemas()
    POST /patients/<id>/tools/<name>    serve.run with the body's JSON object as arguments
    GET  /patients/<id>/tools/<name>    the same with no arguments

No write endpoint and no CORS header. Bound to 127.0.0.1 unless told otherwise. A caller is
remote, and never sent a local file, when the server runs with ``remote_only`` (behind a
proxy), is bound to anything but a loopback address, the request does not come from a loopback
address, or it carries a proxy's header. Headers can only make a caller remote, never local.

Before anything else a request is checked: on a loopback bind without ``remote_only`` its Host
must name this machine and port (a hostile page that rebinds its domain to 127.0.0.1 sends its
own name); a request
with an Origin header (a browser page's) is refused on every bind; a proxied request needs a
token. With ``TUMORKIT_TOKEN`` set every request needs it as a bearer token, compared in
constant time and never logged. A log line holds the method, the route's shape and the status:
never a patient id, an argument or a result.
"""

from __future__ import annotations

import hmac
import ipaddress
import json
import socket
import sys
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import unquote, urlsplit

import tumorkit
from tumorkit import serve
from tumorkit.agent import tools

MAX_SEGMENT = 200    # characters of one path segment
MAX_LENGTH_DIGITS = 10  # a Content-Length longer than this is refused before int() sees it
READ_TIMEOUT = 10    # seconds a socket read may wait
TOOL_ROUTE = "/patients/<id>/tools/<name>"
LOCAL_NAMES = ("localhost", "127.0.0.1", "[::1]")
PROXY_HEADERS = ("Forwarded", "X-Forwarded-For", "X-Real-IP", "Via")
NO_TOKEN = ("a host that is not a loopback address needs TUMORKIT_TOKEN set, or "
            "anyone who can reach the port could read the store")
NO_TOKEN_REMOTE = ("--remote-only treats every caller as remote and needs TUMORKIT_TOKEN set: "
                   "behind a proxy every caller would otherwise read the store")
ASCII_TOKEN = "TUMORKIT_TOKEN must be ASCII (a header cannot carry anything else intact)"
PROXIED = ("a request through a proxy (it carries Forwarded, X-Forwarded-For, X-Real-IP or "
           "Via) is served only by a server started with --remote-only and TUMORKIT_TOKEN")
BROWSER = ("a request from a browser page (it carries Origin) is not served: serve a front end "
           "through its own server")


def is_loopback(host) -> bool:
    """True for localhost and a loopback address (127.0.0.0/8, ::1, ::ffff:127.0.0.1)."""
    if host == "localhost":
        return True
    try:
        addr = ipaddress.ip_address(str(host).split("%")[0])
    except ValueError:
        return False
    mapped = getattr(addr, "ipv4_mapped", None)
    return addr.is_loopback or bool(mapped and mapped.is_loopback)


class _Handler(BaseHTTPRequestHandler):
    timeout = READ_TIMEOUT  # StreamRequestHandler sets it on the socket
    server_version = "tumorkit"
    sys_version = ""
    default_request_version = "HTTP/1.0"  # so even a refusal of a garbled line has a status line
    shape = "-"
    _sent = False    # the status line has gone out
    _quiet = False   # the reply is not logged (the 500 after a failure logs its own line)
    _read = False    # the request body has been read or drained

    # --- replies and the log ----------------------------------------------------------------
    def _reply(self, status: int, body, headers: dict | None = None) -> None:
        data = json.dumps(body, allow_nan=False).encode("utf-8")
        self._sent = True
        self.send_response(status)
        for k, v in {"Content-Type": "application/json; charset=utf-8",
                     "Content-Length": str(len(data)), "Cache-Control": "no-store",
                     "X-Content-Type-Options": "nosniff", **(headers or {})}.items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(data)

    def _error(self, status: int, message: str, headers: dict | None = None) -> None:
        self._drain()
        self._reply(status, {"error": message, "status": status}, headers)

    def _length(self) -> int | None:
        """The Content-Length as a number: ASCII digits only, at most ``MAX_LENGTH_DIGITS``
        (``str.isdigit`` takes a superscript two, and ``int`` refuses 4,300 digits)."""
        headers = getattr(self, "headers", None)  # none before the request line is parsed
        size = (headers.get("Content-Length", "0") if headers else "0").strip()
        if size.isascii() and size.isdigit() and len(size) <= MAX_LENGTH_DIGITS:
            return int(size)
        return None

    def _drain(self) -> None:
        """Read and drop up to ``MAX_BODY`` bytes of a body not read yet, so that a refusal is
        not lost to a connection reset when the socket closes with data unread."""
        headers = getattr(self, "headers", None)
        if (self._read or getattr(self, "command", None) != "POST" or headers is None
                or "Transfer-Encoding" in headers):
            return
        self._read = True
        n = self._length()
        if n:
            try:
                self.rfile.read(min(n, serve.MAX_BODY))
            except OSError:
                pass

    def send_error(self, code, message=None, explain=None):
        """The standard library's own refusals (a request line it cannot parse, an unknown
        method), as JSON without echoing what was sent."""
        self.close_connection = True
        try:
            phrase = HTTPStatus(code).phrase.lower()
        except ValueError:
            phrase = "error"
        self._error(code, phrase)

    def log_request(self, code="-", size="-"):
        if self._quiet:
            return
        method = self.command if self.command in ("GET", "POST") else "other"
        self.server.log(f"{method} {self.shape} {int(code) if isinstance(code, int) else code}")

    def log_message(self, format, *args):  # noqa: A002  the base class's name
        """Nothing else is logged: the base class's lines hold the path and the caller's text."""

    def handle_one_request(self):
        """The base class's, with any failure answered as a JSON 500 (when nothing has gone
        out yet) and one log line, never a traceback."""
        try:
            super().handle_one_request()
        except Exception:  # noqa: BLE001  no request stops the server or reaches stderr
            self.close_connection = True
            self.server.log("other - 500")
            if not self._sent:
                self._quiet = True
                try:
                    self._error(500, "the server failed on this request")
                except Exception:  # noqa: BLE001  the connection is gone
                    pass

    # --- methods ------------------------------------------------------------------------------
    def __getattr__(self, name):
        if name.startswith("do_"):  # every method but GET and POST
            return self._not_allowed
        raise AttributeError(name)

    def _not_allowed(self) -> None:
        if self._admitted():
            self._error(405, "only GET and POST", {"Allow": "GET, POST"})

    def do_GET(self) -> None:  # noqa: N802  the base class's name
        if self._admitted():
            self._route("GET")

    def do_POST(self) -> None:  # noqa: N802
        if self._admitted():
            self._route("POST")

    # --- who may ask ----------------------------------------------------------------------------
    def _admitted(self) -> bool:
        """The Host on a loopback bind without ``remote_only``, no Origin, no proxy without a
        token, then the token. Under ``remote_only`` every caller needs the token, which a
        rebinding page cannot know, so the Host is not checked there (a proxy may pass the
        public one upstream)."""
        s = self.server
        if s.loopback and not s.remote_only and not self._host_ok():
            self._error(421, "the Host header must name this machine (localhost, 127.0.0.1 or "
                             f"[::1]) and port {s.server_address[1]}")
            return False
        if "Origin" in self.headers:
            self._error(403, BROWSER)
            return False
        if self._proxied and not s.token:
            self._error(403, PROXIED)
            return False
        return self._authorized()

    def _host_ok(self) -> bool:
        hosts = self.headers.get_all("Host") or []
        if len(hosts) != 1:
            return False
        port = self.server.server_address[1]
        ok = {f"{name}:{port}" for name in LOCAL_NAMES}
        if port == 80:
            ok.update(LOCAL_NAMES)
        return hosts[0].strip().lower() in ok

    @property
    def _proxied(self) -> bool:
        return any(h in self.headers for h in PROXY_HEADERS)

    def _authorized(self) -> bool:
        token = self.server.token
        if not token:
            return True
        scheme, _, given = self.headers.get("Authorization", "").partition(" ")
        if scheme.lower() == "bearer" and hmac.compare_digest(
                given.strip().encode("utf-8", "replace"), token.encode("ascii")):
            return True
        self._error(401, "a bearer token is needed", {"WWW-Authenticate": "Bearer"})
        return False

    @property
    def _remote(self) -> bool:
        s = self.server
        return (s.remote_only or not s.loopback or self._proxied
                or not is_loopback(self.client_address[0]))

    # --- routes -------------------------------------------------------------------------------
    def _route(self, method: str) -> None:
        raw = urlsplit(self.path).path.split("/")[1:]
        if any(len(s) > MAX_SEGMENT for s in raw):
            return self._error(414, f"a path segment is at most {MAX_SEGMENT} characters")
        parts = [unquote(s) for s in raw]
        if len(parts) == 1 and parts[0] in ("health", "patients", "tools"):
            self.shape = "/" + parts[0]
            if method != "GET":
                return self._error(405, "only GET", {"Allow": "GET"})
            if parts[0] == "health":
                return self._reply(200, {"ok": True, "version": tumorkit.__version__})
            if parts[0] == "tools":
                return self._reply(200, tools.schemas())
            return self._reply(200, serve.patients(self.server.store, self._remote))
        if len(parts) == 4 and parts[0] == "patients" and parts[2] == "tools":
            self.shape = TOOL_ROUTE
            args = {} if method == "GET" else self._body()
            if args is None:
                return None
            return self._tool(parts[1], parts[3], args)
        self.shape = "<other>"
        return self._error(404, "no such route; the routes are /health, /patients, /tools and "
                                f"{TOOL_ROUTE}")

    def _body(self) -> dict | None:
        """The request body as a JSON object (none is no arguments), or None after a refusal."""
        if "Transfer-Encoding" in self.headers:
            self.close_connection = True
            self._error(411, "send the body with a Content-Length")
            return None
        n = self._length()
        if n is None:
            self._read = True  # its length is unknown, so nothing can be drained
            self._error(400, "Content-Length must be a whole number of at most "
                             f"{MAX_LENGTH_DIGITS} ASCII digits")
            return None
        if n > serve.MAX_BODY:
            self._error(413, f"a body is at most {serve.MAX_BODY} bytes")
            return None
        self._read = True
        if n == 0:
            return {}
        try:
            data = self.rfile.read(n)
        except OSError:  # a timeout included
            self.close_connection = True
            self._error(408, "the body did not arrive in time")
            return None
        try:
            args = serve.read_json(data.decode("utf-8"))
        except (UnicodeDecodeError, ValueError):
            self._error(400, "the body is not JSON")
            return None
        if not isinstance(args, dict):
            self._error(400, "the body must be a JSON object of arguments")
            return None
        return args

    def _tool(self, patient_id: str, name: str, args: dict) -> None:
        if name not in tools.TOOLS:
            return self._error(404, f"unknown tool {name[:serve.QUOTE]!r}; the tools are "
                                    f"{', '.join(tools.TOOLS)}")
        out = serve.run(self.server.store, patient_id, name, args, self._remote)
        status = {"unknown": 404, "unreadable": 409, "local": 403}.get(out.get("refused"))
        if status is None:
            status = 422 if "error" in out else 200
        return self._reply(status, out)


class _Server(ThreadingHTTPServer):
    daemon_threads = True

    def handle_error(self, request, client_address):
        """A failure outside a request's own handling (a connection reset at the end): one log
        line, no traceback and no client address."""
        self.log("other - 500")


class _Server6(_Server):
    address_family = socket.AF_INET6


def make_server(store, host: str = "127.0.0.1", port: int = 8765, token: str | None = None,
                log=None, remote_only: bool = False) -> ThreadingHTTPServer:
    """A server over ``store``, not yet serving (call ``serve_forever``). ``log`` takes each log
    line (default: stderr). ``remote_only``: every caller is remote and needs the token, for a
    server behind a proxy. Raises ValueError for a non-loopback host or ``remote_only`` without
    a token, and for a token that is not ASCII."""
    loopback = is_loopback(host)
    if token and not token.isascii():
        raise ValueError(ASCII_TOKEN)
    if remote_only and not token:
        raise ValueError(NO_TOKEN_REMOTE)
    if not loopback and not token:
        raise ValueError(NO_TOKEN)
    server = (_Server6 if ":" in host else _Server)((host, port), _Handler)
    server.store, server.token, server.loopback = store, token or None, loopback
    server.remote_only = remote_only
    server.log = log or (lambda line: print(line, file=sys.stderr, flush=True))
    return server
