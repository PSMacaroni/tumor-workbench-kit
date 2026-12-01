"""The kit's tools as a Model Context Protocol server over stdio (docs/serve.md).

Dual-era, as the specification allows: revision 2026-07-28 (stateless: every request carries
its protocol version and the client's capabilities in ``_meta``; ``server/discover``) and, for
clients that open with the ``initialize`` handshake, revision 2025-11-25 (``initialize``, the
``notifications/initialized`` notification, ``ping``). Both serve ``tools/list`` and
``tools/call``. One JSON-RPC message per line in and out; stdout carries protocol messages only.

The tools are the registry's (``tools.schemas()``), each with one more required argument,
``patient`` (a file's id), plus ``list_patients``. A result is the JSON ``serve.run`` returns,
untouched, as text content and as structured content. Every file is served as to a remote
caller: a file holding local data never is.
"""

from __future__ import annotations

import copy
import json
import sys

import tumorkit
from tumorkit import serve
from tumorkit.agent import tools
from tumorkit.store import FILE_ID

MODERN = "2026-07-28"
LEGACY = "2025-11-25"
SUPPORTED = [MODERN, LEGACY]
VERSION_KEY = "io.modelcontextprotocol/protocolVersion"
CAPS_KEY = "io.modelcontextprotocol/clientCapabilities"
SERVER_KEY = "io.modelcontextprotocol/serverInfo"
SERVER = {"name": "tumorkit", "title": "Tumor Workbench Kit", "version": tumorkit.__version__}
CAPABILITIES = {"tools": {}}
CACHE = {"ttlMs": 300_000, "cacheScope": "public"}  # the tool list holds no patient data
INSTRUCTIONS = ("Read-only tools over a store of patient files. Call list_patients for the "
                "files' ids, then a tool with patient set to one. Findings and alerts carry "
                "their evidence label (observed, model inference or hypothesis), and every "
                "result lists the refs it rests on. Files that hold local data are not served "
                "over MCP.")
LIST_PATIENTS = ("The patient files this server serves: id, title, cancer, kind, versions and "
                 "the number of alerts, and how many files were left out (unreadable, or "
                 "holding local data, which is not served over MCP).")
PATIENT = {"type": "string", "pattern": f"^{FILE_ID.pattern}$",  # the store's one id rule
           "description": "the patient file's id, as list_patients gives it"}

PARSE_ERROR, INVALID_REQUEST, NOT_FOUND, INVALID_PARAMS, INTERNAL = (
    -32700, -32600, -32601, -32602, -32603)
UNSUPPORTED_VERSION = -32022
NO_VERSION = ("no protocol version: send initialize first, or carry "
              f"{VERSION_KEY} and {CAPS_KEY} in params._meta")


def tool_list() -> list[dict]:
    """``list_patients`` and every registry tool with ``patient`` added as required."""
    out = [{"name": "list_patients", "description": LIST_PATIENTS,
            "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False}}]
    for s in tools.schemas():
        schema = copy.deepcopy(s["parameters"])
        schema["properties"] = {"patient": PATIENT, **schema.get("properties", {})}
        schema["required"] = ["patient", *schema.get("required", [])]
        out.append({"name": s["name"], "description": s["description"], "inputSchema": schema})
    return out


class _Refused(Exception):
    def __init__(self, code: int, message: str, data=None):
        super().__init__(message)
        self.code, self.message, self.data = code, message, data


def _call(params: dict, store) -> dict:
    name, arguments = params.get("name"), params.get("arguments", {})
    if not isinstance(name, str):
        raise _Refused(INVALID_PARAMS, "Invalid params: name must be a tool's name")
    if not isinstance(arguments, dict):
        raise _Refused(INVALID_PARAMS, "Invalid params: arguments must be a JSON object")
    if name == "list_patients":
        out = (serve.patients(store, remote=True, mcp=True) if not arguments else
               {"tool": name, "error": "list_patients takes no arguments", "refs": []})
    elif name not in tools.TOOLS:
        raise _Refused(INVALID_PARAMS, f"Unknown tool: {name[:serve.QUOTE]}")
    else:
        args = dict(arguments)
        patient = args.pop("patient", None)
        out = (serve.run(store, patient, name, args, remote=True, mcp=True)
               if isinstance(patient, str) else
               {"tool": name, "error": "patient: a file's id (a string) is needed",
                "refs": []})
    return {"content": [{"type": "text", "text": json.dumps(out, allow_nan=False)}],
            "structuredContent": out, "isError": "error" in out}


def _modern(method: str, params: dict, meta: dict, store) -> dict:
    version = meta.get(VERSION_KEY)
    if version != MODERN:
        raise _Refused(UNSUPPORTED_VERSION, f"Unsupported protocol version: {MODERN} is served "
                       f"by request, {LEGACY} through initialize only",
                       {"supported": SUPPORTED, "requested": str(version)[:serve.QUOTE]})
    if not isinstance(meta.get(CAPS_KEY), dict):
        raise _Refused(INVALID_PARAMS, f"Invalid params: _meta needs {CAPS_KEY}")
    if method == "server/discover":
        out = {"supportedVersions": SUPPORTED, "capabilities": CAPABILITIES,
               "instructions": INSTRUCTIONS, **CACHE}
    elif method == "tools/list":
        out = {"tools": tool_list(), **CACHE}
    elif method == "tools/call":
        out = _call(params, store)
    else:
        raise _Refused(NOT_FOUND, f"Method not found: {method[:serve.QUOTE]}")
    return {"resultType": "complete", **out, "_meta": {SERVER_KEY: SERVER}}


def _legacy(method: str, params: dict, store, session: dict | None) -> dict:
    if method == "initialize":
        if not isinstance(params.get("protocolVersion"), str):
            raise _Refused(INVALID_PARAMS, "Invalid params: protocolVersion must be text")
        if session is not None:
            session["version"] = LEGACY
        # the client's version is answered with the one handshake revision served here
        return {"protocolVersion": LEGACY, "capabilities": CAPABILITIES, "serverInfo": SERVER,
                "instructions": INSTRUCTIONS}
    if method == "ping":
        return {}
    if method not in ("tools/list", "tools/call", "server/discover"):
        raise _Refused(NOT_FOUND, f"Method not found: {method[:serve.QUOTE]}")
    if not (session or {}).get("version"):
        raise _Refused(INVALID_PARAMS, f"Invalid params: {NO_VERSION}")
    if method == "server/discover":
        raise _Refused(INVALID_PARAMS, f"Invalid params: server/discover needs {VERSION_KEY}")
    return {"tools": tool_list()} if method == "tools/list" else _call(params, store)


def _error(id_, code: int, message: str, data=None) -> dict:
    out = {"jsonrpc": "2.0", **({"id": id_} if id_ is not None else {}),
           "error": {"code": code, "message": message}}
    if data is not None:
        out["error"]["data"] = data
    return out


def _valid_id(x) -> bool:
    return isinstance(x, str) or (isinstance(x, int) and not isinstance(x, bool))


def handle(message, store, session: dict | None = None) -> dict | None:
    """The answer to one message, None for a notification. Never raises. ``session``: a dict
    the stdio loop keeps for clients that open with ``initialize``. Called with two arguments
    it serves the stateless revision (requests with the 2026-07-28 ``_meta``) only: without a
    session an ``initialize`` is answered but not remembered, so a 2025-11-25 client can never
    get past it."""
    if not isinstance(message, dict):
        return _error(None, INVALID_REQUEST, "Invalid Request: one JSON object per line")
    method = message.get("method")
    if "id" not in message:
        if method == "notifications/initialized" and session is not None:
            session["initialized"] = True
        return None  # a notification is never answered; the others change nothing here
    id_ = message["id"] if _valid_id(message["id"]) else None
    params = message.get("params", {})
    if (message.get("jsonrpc") != "2.0" or id_ is None or not isinstance(method, str)
            or not isinstance(params, dict)):
        return _error(id_, INVALID_REQUEST, "Invalid Request: jsonrpc 2.0, a string or "
                                            "integer id, a method and object params are needed")
    meta = params.get("_meta")
    try:
        if isinstance(meta, dict) and VERSION_KEY in meta:
            result = _modern(method, params, meta, store)
        else:
            result = _legacy(method, params, store, session)
    except _Refused as r:
        return _error(id_, r.code, r.message, r.data)
    except Exception as err:  # noqa: BLE001  no line stops the server
        return _error(id_, INTERNAL, f"Internal error ({type(err).__name__})")
    return {"jsonrpc": "2.0", "id": id_, "result": result}


def answer(line, store, session: dict | None = None) -> dict | None:
    """``handle`` for one line as it arrives (bytes or text): the parse error when it is not
    JSON, None for a blank line."""
    try:
        text = line.decode("utf-8") if isinstance(line, bytes) else line
        if not text.strip():
            return None
        message = serve.read_json(text)
    except (UnicodeDecodeError, ValueError):
        return _error(None, PARSE_ERROR, "Parse error: the line is not JSON")
    return handle(message, store, session)


def serve_stdio(store, stdin=None, stdout=None, log=None) -> None:
    """Answer each line of ``stdin`` on ``stdout`` until end of input. A line over
    ``serve.MAX_BODY`` bytes is refused unread."""
    stdin = stdin or sys.stdin.buffer
    stdout = stdout or sys.stdout.buffer
    log = log or (lambda text: print(text, file=sys.stderr, flush=True))
    session: dict = {}
    log(f"tumorkit MCP server on stdio ({MODERN}; {LEGACY} by initialize); "
        f"{len(store.ids())} files in the store")
    while True:
        line = stdin.readline(serve.MAX_BODY + 1)
        if not line:
            return
        if len(line) > serve.MAX_BODY and not line.endswith(b"\n"):
            while (rest := stdin.readline(serve.MAX_BODY)) and not rest.endswith(b"\n"):
                pass
            reply = _error(None, INVALID_REQUEST,
                           f"Invalid Request: a message is at most {serve.MAX_BODY} bytes")
        else:
            reply = answer(line, store, session)
        if reply is not None:
            stdout.write(json.dumps(reply, allow_nan=False).encode("ascii") + b"\n")
            stdout.flush()
