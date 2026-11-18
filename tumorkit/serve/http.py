"""A small read-only JSON API over the kit's tools (docs/serve.md), standard library only.

    GET  /health                        {"ok": true, "version": ...}
    GET  /patients                      serve.patients
    GET  /tools                         tools.schemas()
    POST /patients/<id>/tools/<name>    serve.run with the body's JSON object as arguments
    GET  /patients/<id>/tools/<name>    the same with no arguments

No write endpoint and no CORS header: a front end on another origin is served through its own
server. Bound to 127.0.0.1 unless told otherwise; a caller is remote when the server is bound to
anything but a loopback address or the request does not come from one, and a remote caller is
never sent a local file. With ``TUMORKIT_TOKEN`` set every request needs it as a bearer token,
compared in constant time and never logged. A log line holds the method, the route's shape and
the status: never a patient id, an argument or a result.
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
READ_TIMEOUT = 10    # seconds a socket read may wait
TOOL_ROUTE = "/patients/<id>/tools/<name>"
NO_TOKEN = ("a host that is not a loopback address needs TUMORKIT_TOKEN set, or "
            "anyone who can reach the port could read the store")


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

    # --- replies and the log ----------------------------------------------------------------
    def _reply(self, status: int, body, headers: dict | None = None) -> None:
        data = json.dumps(body, allow_nan=False).encode("utf-8")
        self.send_response(status)
        for k, v in {"Content-Type": "application/json; charset=utf-8",
                     "Content-Length": str(len(data)), "Cache-Control": "no-store",
                     "X-Content-Type-Options": "nosniff", **(headers or {})}.items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(data)

    def _error(self, status: int, message: str, headers: dict | None = None) -> None:
        self._reply(status, {"error": message, "status": status}, headers)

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
        method = self.command if self.command in ("GET", "POST") else "other"
        self.server.log(f"{method} {self.shape} {int(code) if isinstance(code, int) else code}")

    def log_message(self, format, *args):  # noqa: A002  the base class's name
        """Nothing else is logged: the base class's lines hold the path and the caller's text."""

    # --- methods ------------------------------------------------------------------------------
    def __getattr__(self, name):
        if name.startswith("do_"):  # every method but GET and POST
            return self._not_allowed
        raise AttributeError(name)

    def _not_allowed(self) -> None:
        if self._authorized():
            self._error(405, "only GET and POST", {"Allow": "GET, POST"})

    def do_GET(self) -> None:  # noqa: N802  the base class's name
        if self._authorized():
            self._route("GET")

    def do_POST(self) -> None:  # noqa: N802
        if self._authorized():
            self._route("POST")

    def _authorized(self) -> bool:
        token = self.server.token
        if not token:
            return True
        scheme, _, given = self.headers.get("Authorization", "").partition(" ")
        if scheme.lower() == "bearer" and hmac.compare_digest(
                given.strip().encode("utf-8", "replace"), token.encode("utf-8", "replace")):
            return True
        self._error(401, "a bearer token is needed", {"WWW-Authenticate": "Bearer"})
        return False

    @property
    def _remote(self) -> bool:
        return not self.server.loopback or not is_loopback(self.client_address[0])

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
            self._error(411, "send the body with a Content-Length")
            return None
        size = self.headers.get("Content-Length", "0").strip()
        if not size.isdigit():
            self._error(400, "Content-Length is not a whole number")
            return None
        if int(size) > serve.MAX_BODY:
            self._error(413, f"a body is at most {serve.MAX_BODY} bytes")
            return None
        if int(size) == 0:
            return {}
        try:
            data = self.rfile.read(int(size))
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


def make_server(store, host: str = "127.0.0.1", port: int = 8765, token: str | None = None,
                log=None) -> ThreadingHTTPServer:
    """A server over ``store``, not yet serving (call ``serve_forever``). ``log`` takes each log
    line (default: stderr). Raises ValueError for a non-loopback host without a token."""
    loopback = is_loopback(host)
    if not loopback and not token:
        raise ValueError(NO_TOKEN)
    cls = ThreadingHTTPServer
    if ":" in host:
        cls = type("Server6", (ThreadingHTTPServer,), {"address_family": socket.AF_INET6})
    server = cls((host, port), _Handler)
    server.daemon_threads = True
    server.store, server.token, server.loopback = store, token or None, loopback
    server.log = log or (lambda line: print(line, file=sys.stderr, flush=True))
    return server
