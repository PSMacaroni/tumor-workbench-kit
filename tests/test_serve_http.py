"""The HTTP door: every route on a store of the two synthetic patients, a local copy and a broken
file; the loopback rule, the token, the limits, the log; results equal to ``tools.call``."""

import json
import re
import socket
import threading
from dataclasses import replace
from http.client import HTTPConnection

import pytest

import tumorkit
from tumorkit import serve, synthetic
from tumorkit.agent import tools
from tumorkit.serve import __main__ as cli
from tumorkit.serve import http
from tumorkit.store import Store

TOKEN = "synthetic-test-token-7f3a"
BREAST, CRC, LOCAL = "SYN-BREAST-001", "SYN-CRC-001", "LOCAL-1"
SHAPES = {"/health", "/patients", "/tools", http.TOOL_ROUTE, "<other>", "-"}


def _store(root) -> Store:
    store = Store(root)
    synthetic.write(store)
    store.save(replace(store.load(CRC), id=LOCAL, kind="local"))
    (store.root / "broken.json").write_text("{ not json", encoding="utf-8")
    return store


def _start(store, token=None):
    logs = []
    server = http.make_server(store, "127.0.0.1", 0, token=token, log=logs.append)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, logs


@pytest.fixture(scope="module")
def site(tmp_path_factory):
    store = _store(tmp_path_factory.mktemp("store"))
    server, logs = _start(store)
    yield store, server, logs
    server.shutdown()
    server.server_close()


@pytest.fixture(scope="module")
def locked(tmp_path_factory):
    store = _store(tmp_path_factory.mktemp("locked"))
    server, logs = _start(store, TOKEN)
    yield server, logs
    server.shutdown()
    server.server_close()


def _ask(server, method, path, body=None, headers=None):
    conn = HTTPConnection("127.0.0.1", server.server_address[1], timeout=60)
    data = body if body is None or isinstance(body, bytes) else json.dumps(body).encode()
    conn.request(method, path, body=data, headers=headers or {})
    r = conn.getresponse()
    raw = r.read()
    conn.close()
    return r.status, json.loads(raw), {k.lower(): v for k, v in r.getheaders()}, raw


def _raw(server, data: bytes):
    with socket.create_connection(("127.0.0.1", server.server_address[1]), timeout=60) as s:
        s.sendall(data)
        chunks = []
        while chunk := s.recv(65536):
            chunks.append(chunk)
    head, _, body = b"".join(chunks).partition(b"\r\n\r\n")
    return int(head.split()[1]), json.loads(body)


def test_health_tools_and_no_cors(site):
    _, server, _ = site
    status, body, headers, _ = _ask(server, "GET", "/health")
    assert (status, body) == (200, {"ok": True, "version": tumorkit.__version__})
    assert headers["content-type"].startswith("application/json")
    assert not any(k.startswith("access-control") for k in headers)
    status, body, _, _ = _ask(server, "GET", "/tools")
    assert (status, body) == (200, tools.schemas())


def test_patients_on_loopback_lists_local_and_counts_the_broken_file(site):
    _, server, _ = site
    status, body, _, _ = _ask(server, "GET", "/patients")
    assert status == 200
    assert [r["id"] for r in body["patients"]] == [LOCAL, BREAST, CRC]
    assert all(tuple(r) == serve.ROW_KEYS for r in body["patients"])
    assert body["left_out"] == {"unreadable": 1, "local": 0}


@pytest.mark.parametrize("name", list(tools.TOOLS))
def test_every_tool_equals_tools_call(site, name):
    store, server, _ = site
    file = store.load(BREAST)
    args = {"entry": {"id": "e0003"}, "compare_versions": {"a": 1, "b": 3},
            "search": {"text": "CT"}}.get(name, {})
    method = "POST" if args else "GET"
    status, body, _, _ = _ask(server, method, f"/patients/{BREAST}/tools/{name}", args or None)
    assert (status, body) == (200, tools.call(file, name, args))


def test_findings_and_alerts_text_untouched(site):
    store, server, _ = site
    file = store.load(BREAST)
    for name in ("findings", "alerts"):
        _, body, _, _ = _ask(server, "GET", f"/patients/{BREAST}/tools/{name}")
        assert body == tools.call(file, name, {})
        assert body[name]  # the synthetic patient has some, so the check is not empty


def test_bad_arguments_unknown_tool_unknown_ids(site):
    store, server, _ = site
    status, body, _, _ = _ask(server, "POST", f"/patients/{BREAST}/tools/compare_versions",
                              {"a": "one", "b": 2})
    assert status == 422
    assert body == tools.call(store.load(BREAST), "compare_versions", {"a": "one", "b": 2})
    status, body, _, _ = _ask(server, "POST", f"/patients/{BREAST}/tools/delete", {})
    assert status == 404 and "unknown tool" in body["error"]
    for pid in ("P-9999", "..", "%2E%2E", "..%2F..%2Fetc", "broken.json", ""):
        status, body, _, _ = _ask(server, "GET", f"/patients/{pid}/tools/profile")
        assert status == 404 and body["refused"] == "unknown", pid
        assert body["error"] == serve.UNKNOWN
    status, body, _, _ = _ask(server, "GET", "/patients/broken/tools/profile")
    assert status == 409 and body["refused"] == "unreadable"


def test_limits(site, monkeypatch):
    _, server, _ = site
    status, _, _, _ = _ask(server, "GET", f"/patients/{'x' * 300}/tools/profile")
    assert status == 414
    path = f"/patients/{BREAST}/tools/search"
    status, body = _raw(server, f"POST {path} HTTP/1.1\r\nHost: x\r\nContent-Length: "
                                f"{serve.MAX_BODY + 1}\r\n\r\n".encode())
    assert status == 413 and body["status"] == 413
    for data in (b"not json", b"[1, 2]", b'{"text": NaN}', b"\xff\xfe", b"[" * 5000 + b"]" * 5000):
        status, body, _, _ = _ask(server, "POST", path, data)
        assert status == 400, data[:20]
    status, body, _, _ = _ask(server, "POST", path, b"", {"Transfer-Encoding": "chunked"})
    assert status == 411
    status, body, _, _ = _ask(server, "POST", path, None, {"Content-Length": "-4"})
    assert status == 400
    monkeypatch.setattr(http._Handler, "timeout", 0.5)
    status, body = _raw(server, f"POST {path} HTTP/1.1\r\nHost: x\r\nContent-Length: 10\r\n\r\n"
                                "ab".encode())
    assert status == 408


def test_routes_and_methods(site):
    _, server, _ = site
    for path in ("/", "/nope", "/health/", "/patients/x", f"/patients/{BREAST}/tools",
                 f"/patients/{BREAST}/files/profile"):
        assert _ask(server, "GET", path)[0] == 404, path
    for method in ("PUT", "DELETE", "PATCH", "OPTIONS", "FOO"):
        status, body, headers, _ = _ask(server, method, "/patients")
        assert status == 405 and headers["allow"] == "GET, POST", method
    assert _ask(server, "POST", "/health", {})[0] == 405
    status, body = _raw(server, b"GARBAGE\r\n\r\n")
    assert status == 400 and body["status"] == 400


def test_allowed():
    file = synthetic.build()[0]
    local = replace(file, kind="local")
    assert serve.allowed(file, remote=True) is None
    assert serve.allowed(file, remote=True, mcp=True) is None
    assert serve.allowed(local, remote=False) is None
    assert serve.allowed(local, remote=True) == serve.LOCAL_REMOTE
    assert serve.allowed(local, remote=False, mcp=True) == serve.LOCAL_MCP


def test_is_loopback():
    for host in ("127.0.0.1", "127.8.9.1", "::1", "::ffff:127.0.0.1", "localhost"):
        assert http.is_loopback(host), host
    for host in ("0.0.0.0", "10.0.0.5", "192.168.1.2", "::", "", "example", None, "::ffff:8.8.8.8"):
        assert not http.is_loopback(host), host


def test_local_file_refused_to_a_remote_caller(site):
    store, server, _ = site
    server.loopback = False  # as when bound to a public address
    try:
        _, body, _, _ = _ask(server, "GET", "/patients")
        assert LOCAL not in [r["id"] for r in body["patients"]]
        assert body["left_out"] == {"unreadable": 1, "local": 1}
        status, body, _, _ = _ask(server, "GET", f"/patients/{LOCAL}/tools/profile")
        assert status == 403
        assert body == {"tool": "profile", "error": serve.LOCAL_REMOTE, "refs": [],
                        "refused": "local", "patient": LOCAL}
    finally:
        server.loopback = True
    status, body, _, _ = _ask(server, "GET", f"/patients/{LOCAL}/tools/profile")
    assert (status, body) == (200, tools.call(store.load(LOCAL), "profile", {}))


def test_token(locked):
    server, logs = locked
    assert _ask(server, "GET", "/health")[0] == 401
    assert _ask(server, "GET", "/health", headers={"Authorization": "Bearer wrong"})[0] == 401
    assert _ask(server, "GET", "/health", headers={"Authorization": TOKEN})[0] == 401
    assert _ask(server, "DELETE", "/health")[0] == 401
    seen = []
    for path in ("/health", "/patients", f"/patients/{BREAST}/tools/profile", "/nope"):
        status, _, headers, raw = _ask(server, "GET", path,
                                       headers={"Authorization": f"Bearer {TOKEN}"})
        seen += [raw.decode(), json.dumps(headers)]
        assert status in (200, 404)
    assert not any(TOKEN in s for s in seen + logs)


def test_non_loopback_needs_a_token(tmp_path, monkeypatch, capsys):
    with pytest.raises(ValueError, match="TUMORKIT_TOKEN"):
        http.make_server(Store(tmp_path), "0.0.0.0", 0)
    monkeypatch.delenv("TUMORKIT_TOKEN", raising=False)
    assert cli.main(["http", "--home", str(tmp_path), "--host", "0.0.0.0", "--port", "0"]) == 2
    assert "TUMORKIT_TOKEN" in capsys.readouterr().err
    monkeypatch.delenv("TUMORKIT_HOME", raising=False)
    assert cli.main(["http"]) == 2
    assert cli.main(["mcp", "--home", str(tmp_path / "missing")]) == 2
    assert not (tmp_path / "missing").exists()


def test_odd_input_never_breaks_the_server(site):
    _, server, _ = site
    for data in (b"\r\n\r\n", b"GET\r\n\r\n", b"GET / HTTP/9.9\r\n\r\n",
                 b"GET /" + b"a" * 70000 + b" HTTP/1.1\r\n\r\n",
                 b"POST /patients/x/tools/profile HTTP/1.1\r\nContent-Length: zz\r\n\r\n",
                 "GET /patients/é/tools/profile HTTP/1.1\r\n\r\n".encode()):
        try:
            status, body = _raw(server, data)
        except (ValueError, IndexError, OSError):  # a garbled line may be closed unanswered
            continue
        assert 400 <= status < 600 and isinstance(body, dict) and "error" in body, data[:30]
    assert _ask(server, "GET", "/health")[0] == 200


def test_log_holds_no_id_argument_or_result(site):
    store, server, logs = site
    _ask(server, "POST", f"/patients/{BREAST}/tools/search", {"text": "zebra-unique-query"})
    _ask(server, "GET", f"/patients/{LOCAL}/tools/profile")
    assert logs
    line = re.compile(r"(GET|POST|other) (\S+) (\d{3})")
    for entry in logs:
        m = line.fullmatch(entry)
        assert m and m.group(2) in SHAPES, entry
    text = "\n".join(logs)
    ids = set(store.ids()) | {"P-9999", "%2E%2E"}
    assert not any(i in text for i in ids)
    assert "zebra" not in text and "Synthetic" not in text and "x" * 50 not in text
