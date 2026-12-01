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
  kind, versions, `alerts`, and `problem` when a workbench cannot read the file) and counts
  the files left out, unreadable or local; it never names them. `alerts` is `cohort.row`'s
  count of open alerts: those raised on the file's latest version (review marks are not read).
  `run(store, patient_id, name, args, remote, mcp=False)` loads the file, applies the rule
  and returns `tools.call` untouched; an unknown id, an unreadable file and a refused file come
  back as an error object whose `refused` is `unknown`, `unreadable` or `local`.

## HTTP

```
python -m tumorkit.serve http --home DIR [--port 8765] [--host 127.0.0.1] [--remote-only]
```

`DIR` is a store folder; without `--home` the `TUMORKIT_HOME` environment variable is read. A
folder that does not exist is refused, not made. `--remote-only` (or
`TUMORKIT_SERVE_REMOTE=1`) treats every caller as remote and needs `TUMORKIT_TOKEN`: it is for
a server behind a proxy (see below).

| Route | Answer |
|---|---|
| `GET /health` | `{"ok": true, "version": ...}` |
| `GET /patients` | `patients(...)` |
| `GET /tools` | `tools.schemas()` |
| `POST /patients/<id>/tools/<name>` | the tool's result; the body is a JSON object of arguments |
| `GET /patients/<id>/tools/<name>` | the same with no arguments |

Anything else is 404; a method other than GET or POST is 405. A tool's own error (bad
arguments, a tool that cannot read the file) is 422 with the tool's error object, an unknown
tool or patient 404, an unreadable file 409, a refused local file 403. The difference between
404, 403 and 409 tells a caller that a file with that id exists and is local or unreadable;
the rule allows naming a refused file by its id, and nothing of its content is sent.

What it refuses, and why:

- **Callers off this machine get no local file.** The server binds to 127.0.0.1 unless
  `--host` says otherwise. A caller is remote when the server runs with `--remote-only`, is
  bound to anything but a loopback address, the request does not come from a loopback address,
  or the request carries a proxy's header (`Forwarded`, `X-Forwarded-For`, `X-Real-IP`, `Via`).
  Headers can only make a caller remote, never local.
- **Another site's page in the clinician's browser gets nothing.** No CORS header is sent, but
  that alone does not protect a server on 127.0.0.1: a hostile page can point its own domain
  at 127.0.0.1 (DNS rebinding), and its requests then come from this machine and count as the
  page's own origin. Two checks close that. On a loopback bind without `--remote-only`, a
  request whose `Host` is not
  `localhost`, `127.0.0.1` or `[::1]` with the bound port (or has no `Host`) is refused with
  421: a rebound page sends its own name. On every bind, a request with an `Origin` header is
  refused with 403: browsers send it on cross-origin requests and on POSTs, and no browser page
  is served. A front end on another origin is served through its own server, which calls this
  API from the same machine (or over a private network, with a token) and passes on what its
  users may see. That keeps the token out of the browser and the store off the open web.
- **A token, when one is set.** With `TUMORKIT_TOKEN` set, every request must carry
  `Authorization: Bearer <token>`; it is compared in constant time and never printed, logged
  or echoed. It must be ASCII (a header carries nothing else intact). Starting on a host that
  is not a loopback address without a token is refused: anyone who can reach the port could
  read the store.
- **Behind a proxy, start with `--remote-only` and a token.** A reverse proxy on the same
  machine forwards every request from 127.0.0.1, so without the switch every caller on the
  internet would look local: no token needed, local files served. With `--remote-only` every
  caller is remote and needs the token, and starting without one is refused, also on a
  loopback bind. A request that carries a proxy's header reaching a server without a token is
  refused with 403 and a message naming the switch. A proxy needs the switch and a token and
  nothing else: under the switch the Host is not checked, because every caller needs the
  token, which a rebinding page cannot know, so the proxy may pass the public Host upstream.
- **Limits.** A body is at most 64 KiB, must be a JSON object and must come with a
  `Content-Length` of at most 10 ASCII digits (no chunked bodies); NaN, Infinity and numbers
  too large for a float are refused. A socket read waits at most 10 seconds. A path segment is
  at most 200 characters. Each refusal is a JSON error with its status. Before a refusal the
  server reads and drops up to 64 KiB of a body it has not read, so the refusal is not lost to
  a connection reset. It cannot do so for a chunked body or a `Content-Length` it cannot read,
  and of a body over 64 KiB it drops only the first 64 KiB: there the client may see the
  connection reset before the refusal.
- **The log** (stderr) holds one line per request: the method, the route's shape
  (`/patients/<id>/tools/<name>`, never the id) and the status. No patient id, argument or
  result is logged. A failure inside the server is answered with a JSON 500 when nothing has
  been sent yet and logged as `other - 500`, never as a traceback.

A worked example with a synthetic patient (`python -m tumorkit.synthetic workspace` writes
the two synthetic files into the store folder `workspace`):

```
$ python -m tumorkit.synthetic workspace
$ python -m tumorkit.serve http --home workspace
tumorkit HTTP API on http://127.0.0.1:8765 (read-only; Ctrl+C stops it)

$ curl -s http://127.0.0.1:8765/patients
```

answers, for the two synthetic files the kit ships (`tumorkit/examples/`; pinned by
`tests/test_serve_http.py`, which compares this block with a run):

```json
{"patients": [
  {"id": "SYN-BREAST-001", "title": "Synthetic patient: breast cancer, hormone receptor positive",
   "cancer": "breast", "kind": "synthetic", "versions": 14, "alerts": 5, "problem": null},
  {"id": "SYN-CRC-001", "title": "Synthetic patient: colorectal cancer with liver metastases",
   "cancer": "colorectal", "kind": "synthetic", "versions": 9, "alerts": 0, "problem": null}],
 "left_out": {"unreadable": 0, "local": 0}}
```

and a tool call (the answer is cut here to its first keys; the rest lists the entries,
findings and alerts that changed, each with its ref and evidence label):

```
$ curl -s -X POST http://127.0.0.1:8765/patients/SYN-BREAST-001/tools/compare_versions \
       -d '{"a": 1, "b": 3}'
{"tool": "compare_versions", "a": 1, "b": 3, "summary": "Version 1 to 3: 2 entries added,
 17 findings new, 1 finding changed, 1 finding gone.", ...}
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
  gets the unsupported-version error with the versions served, whose message says that
  2025-11-25 is served through `initialize` only (so a client that states 2025-11-25 in
  `_meta` knows to open with the handshake instead of retrying).
- **2025-11-25**, for clients that open with the `initialize` handshake: `initialize`, the
  `notifications/initialized` notification, `ping`, then `tools/list` and `tools/call`. A tool
  call without the handshake and without the modern `_meta` is refused (invalid params). The
  stdio loop keeps the handshake for the process; `mcp.handle(message, store)` called without
  a session serves the stateless revision only.

The `patient` argument's schema is the store's own id rule (`store.FILE_ID` as a pattern), the
same rule the HTTP door's ids meet. Findings and alerts carry their evidence label; every
result lists the refs it rests on.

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
  proxy that terminates TLS in front of it, start the server with `--remote-only` and a token
  (or every caller arrives from the proxy and looks local), and keep the API off the open web.
- **No MCP over HTTP** (the Streamable HTTP transport), no resources or prompts, no pagination
  of the tool list (it is one short page), no cancellation (every call is short and answered
  in order).
- **No limit on the rate of requests**, and the 10-second limit is per socket read, not per
  request: a reverse proxy is the place for both.
