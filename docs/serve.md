# The kit's tools over HTTP and over MCP (`tumorkit/serve/`)

Two read-only doors in front of the tool registry (`tumorkit/agent/tools.py`, see
[agent.md](agent.md)), so that a web front end or an assistant that speaks the Model Context
Protocol can read a store of patient files with the kit's guardrails. Both use the standard
library only. Neither writes to a patient file, and neither works anything out itself: every
answer comes from `tools.call`, `cohort.row` or `Store`. A door adds nothing to a result and
takes nothing from it, so evidence labels (observed, model inference, hypothesis) and refs
arrive as the tool wrote them, and nothing can be said through a door that the app does not say.

## The rule both doors share (`tumorkit/serve/__init__.py`)

- A file of kind **local** is never served to a caller that is not on this machine, and never
  over MCP: an MCP client hands what it reads to a language model, which is usually a remote
  service. It is the rule of `note.REMOTE_OK` (only synthetic and public files go to a remote
  client), imported from there.
- A refused file is named by its id, with the reason, and nothing of its content.
- A patient id is looked up among the ids the store holds (`Store.ids()`) before
  `Store.load` sees it. The doors never turn an id into a path, so `..` or `%2E%2E` is simply
  an id the store does not hold.
- `allowed(file, remote, mcp=False)` says why a file may not be served (None when it may).
  `patients(store, remote, mcp=False)` lists the files that may be served (id, title, cancer,
  kind, versions, the number of alerts, and `problem` when a workbench cannot read the file)
  and counts the files left out, unreadable or local; it never names them.
  `run(store, patient_id, name, args, remote, mcp=False)` loads the file, applies the rule
  and returns `tools.call` untouched; an unknown id, an unreadable file and a refused file come
  back as an error object whose `refused` is `unknown`, `unreadable` or `local`.

## HTTP

```
python -m tumorkit.serve http --home DIR [--port 8765] [--host 127.0.0.1]
```

`DIR` is a store folder; without `--home` the `TUMORKIT_HOME` environment variable is read. A
folder that does not exist is refused, not made.

| Route | Answer |
|---|---|
| `GET /health` | `{"ok": true, "version": ...}` |
| `GET /patients` | `patients(...)` |
| `GET /tools` | `tools.schemas()` |
| `POST /patients/<id>/tools/<name>` | the tool's result; the body is a JSON object of arguments |
| `GET /patients/<id>/tools/<name>` | the same with no arguments |

Anything else is 404; a method other than GET or POST is 405. A tool's own error (bad
arguments, a tool that cannot read the file) is 422 with the tool's error object, an unknown
tool or patient 404, an unreadable file 409, a refused local file 403.

What it refuses, and why:

- **Callers off this machine get no local file.** The server binds to 127.0.0.1 unless
  `--host` says otherwise. When it is bound to anything but a loopback address, or a request
  does not come from one, the caller is remote.
- **A token, when one is set.** With `TUMORKIT_TOKEN` set, every request must carry
  `Authorization: Bearer <token>`; it is compared in constant time and never printed, logged
  or echoed. Starting on a host that is not a loopback address without a token is refused:
  anyone who can reach the port could read the store.
- **Limits.** A body is at most 64 KiB, must be a JSON object and must come with a
  `Content-Length` (no chunked bodies); NaN, Infinity and numbers too large for a float are
  refused. A socket read waits at most 10 seconds. A path segment is at most 200 characters.
  Each refusal is a JSON error with its status.
- **The log** (stderr) holds one line per request: the method, the route's shape
  (`/patients/<id>/tools/<name>`, never the id) and the status. No patient id, argument or
  result is logged.
- **No CORS header.** A browser page on another origin cannot read the API directly. A front
  end on another origin is served through its own server, which calls this API from the same
  machine (or over a private network, with a token) and passes on what its users may see. That
  keeps the token out of the browser and the store off the open web.

A worked example with a synthetic patient (`python -m tumorkit.synthetic workspace` writes
the two synthetic files into the store folder `workspace`):

```
$ python -m tumorkit.synthetic workspace
$ python -m tumorkit.serve http --home workspace
tumorkit HTTP API on http://127.0.0.1:8765 (read-only; Ctrl+C stops it)

$ curl -s http://127.0.0.1:8765/patients
{"patients": [{"id": "SYN-BREAST-001", "title": "Synthetic patient: breast cancer, ...",
  "cancer": "breast", "kind": "synthetic", "versions": 14, "alerts": 5, "problem": null}, ...],
 "left_out": {"unreadable": 0, "local": 0}}

$ curl -s -X POST http://127.0.0.1:8765/patients/SYN-BREAST-001/tools/compare_versions \
       -d '{"a": 1, "b": 3}'
{"tool": "compare_versions", "a": 1, "b": 3, "summary": "...", ..., "refs": [...]}
```

## MCP (stdio)

```
python -m tumorkit.serve mcp --home DIR
```

The server reads one JSON-RPC message per line on stdin and writes one per line on stdout;
stdout carries protocol messages only, and anything for a person goes to stderr. End of input
ends it. A line over 64 KiB is refused unread.

It speaks two revisions of the protocol, as the specification allows a server to:

- **2026-07-28**, the current one, which is stateless: every request carries
  `io.modelcontextprotocol/protocolVersion` and `io.modelcontextprotocol/clientCapabilities` in
  `params._meta`. It answers `server/discover`, `tools/list` and `tools/call`; another version
  gets the unsupported-version error with the versions served.
- **2025-11-25**, for clients that open with the `initialize` handshake: `initialize`, the
  `notifications/initialized` notification, `ping`, then `tools/list` and `tools/call`. A tool
  call without the handshake and without the modern `_meta` is refused (invalid params).

The tools are the registry's, with their names, descriptions and schemas from
`tools.schemas()`, each with one more required string argument, `patient` (the file's id), and
one more tool, `list_patients`, with no arguments. A result is the tool's JSON as text content
and as structured content; a tool's own error, an unknown or unreadable patient and a refused
file are results marked `isError`, so the model can read why. An unknown tool or arguments that
are not an object get the invalid-params error, bad JSON the parse error, a message not in
JSON-RPC's shape the invalid-request error, another method the method-not-found error.

**Only synthetic and public files are served over MCP.** `list_patients` counts the files left
out because they hold local data, and asking for one gets "this file holds local data and is
not served over MCP".

A worked example (2025-11-25 handshake; each message is one line):

```
-> {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-11-25",
    "capabilities": {}, "clientInfo": {"name": "example", "version": "1"}}}
<- {"jsonrpc": "2.0", "id": 1, "result": {"protocolVersion": "2025-11-25",
    "capabilities": {"tools": {}}, "serverInfo": {"name": "tumorkit", ...}, "instructions": "..."}}
-> {"jsonrpc": "2.0", "method": "notifications/initialized"}
-> {"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": "alerts",
    "arguments": {"patient": "SYN-BREAST-001"}}}
<- {"jsonrpc": "2.0", "id": 2, "result": {"content": [{"type": "text", "text": "{\"tool\": ...}"}],
    "structuredContent": {"tool": "alerts", "alerts": [...], "refs": [...]}, "isError": false}}
```

An assistant that launches servers from a configuration file runs the same command, for
example `{"command": "python", "args": ["-m", "tumorkit.serve", "mcp", "--home", "<store>"]}`.

## What is not there

- **No accounts and no access control** beyond the one shared token; everyone who holds it
  reads every file the rule lets through.
- **No write access.** Nothing adds a version, marks a finding, deletes or imports.
- **No TLS.** The HTTP door speaks plain HTTP. For anything but this machine, put a reverse
  proxy that terminates TLS in front of it, keep the token set, and keep the API off the open
  web.
- **No MCP over HTTP** (the Streamable HTTP transport), no resources or prompts, no pagination
  of the tool list (it is one short page), no cancellation (every call is short and answered
  in order).
- **No limit on the rate of requests**, and the 10-second limit is per socket read, not per
  request: a reverse proxy is the place for both.
