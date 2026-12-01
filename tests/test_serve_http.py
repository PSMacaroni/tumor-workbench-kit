"""The HTTP door: every route on a store of the two synthetic patients, a local copy and a broken
file; the loopback rule, the Host and Origin checks, proxies and --remote-only, the token, the
limits, failures, the log; results equal to ``tools.call``; the docs' example."""

import json
import re
import socket
import threading
from dataclasses import replace
from http.client import HTTPConnection
from pathlib import Path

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


def _host(server) -> str:
    return f"Host: 127.0.0.1:{server.server_address[1]}\r\n"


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
    status, body = _raw(server, f"POST {path} HTTP/1.1\r\n{_host(server)}Content-Length: "
                                f"{serve.MAX_BODY + 1}\r\n\r\n".encode())
    assert status == 413 and body["status"] == 413
    for length in (b"\xb2", b"1" * 5000, b"\xd9\xa3", b"12345678901", b"+5", b"0x10"):
        status, body = _raw(server, f"POST {path} HTTP/1.1\r\n{_host(server)}".encode()
                            + b"Content-Length: " + length + b"\r\n\r\n")
        assert status == 400 and "ASCII digits" in body["error"], length[:12]
    for data in (b"not json", b"[1, 2]", b'{"text": NaN}', b"\xff\xfe", b"[" * 5000 + b"]" * 5000):
        status, body, _, _ = _ask(server, "POST", path, data)
        assert status == 400, data[:20]
    status, body, _, _ = _ask(server, "POST", path, b"", {"Transfer-Encoding": "chunked"})
    assert status == 411
    status, body, _, _ = _ask(server, "POST", path, None, {"Content-Length": "-4"})
    assert status == 400
    monkeypatch.setattr(http._Handler, "timeout", 0.5)
    status, body = _raw(server, f"POST {path} HTTP/1.1\r\n{_host(server)}Content-Length: 10"
                                "\r\n\r\nab".encode())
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
    host = _host(server).encode()
    answered = {
        b"GET\r\n\r\n": 400,
        b"GET / HTTP/9.9\r\n\r\n": 505,
        b"GET / HTTP/1.1 extra\r\n\r\n": 400,
        b"POST /patients/x/tools/profile HTTP/1.1\r\n" + host + b"Content-Length: zz\r\n\r\n": 400,
        "GET /patients/é/tools/profile HTTP/1.1\r\n".encode() + host + b"\r\n": 404,
        b"GET /health HTTP/1.1\r\n" + host + b"Bad header line\r\n\r\n": 200,
    }
    for data, expected in answered.items():
        status, body = _raw(server, data)
        assert status == expected and isinstance(body, dict), data[:40]
    # Left unasserted by design: an empty request line, which the standard library closes
    # unanswered, and a request line over 65,536 bytes, which it answers 414 after reading only
    # part of it, so the kernel may reset the connection before the answer is read.
    for data in (b"\r\n\r\n", b"GET /" + b"a" * 70000 + b" HTTP/1.1\r\n\r\n"):
        try:
            _raw(server, data)
        except (ValueError, IndexError, OSError):
            pass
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


# --- fix round 1: rebinding, proxies, the switch, failures, drained bodies, the docs ---------

def test_host_must_name_this_machine(site):
    _, server, _ = site
    port = server.server_address[1]
    for host in (f"localhost:{port}", f"127.0.0.1:{port}", f"[::1]:{port}", f"LOCALHOST:{port}"):
        assert _ask(server, "GET", "/health", headers={"Host": host})[0] == 200, host
    for host in (f"evil.example:{port}", "127.0.0.1", f"127.0.0.1:{port + 1}",
                 f"127.0.0.2:{port}", "localhost.evil.example"):
        status, body, _, _ = _ask(server, "GET", "/patients", headers={"Host": host})
        assert status == 421 and body["status"] == 421, host
    status, body = _raw(server, b"GET /patients HTTP/1.0\r\n\r\n")  # no Host at all
    assert status == 421 and "Host" in body["error"]
    status, _ = _raw(server, b"GET /patients HTTP/1.0\r\n" + _host(server).encode() * 2 + b"\r\n")
    assert status == 421  # two Host headers


def test_without_the_switch_the_host_check_stays_with_a_token(locked):
    server, _ = locked
    headers = {"Host": "kit.example.org", "Authorization": f"Bearer {TOKEN}"}
    assert _ask(server, "GET", "/health", headers=headers)[0] == 421


def test_a_browser_origin_is_refused(site):
    _, server, _ = site
    for origin in ("http://evil.example", f"http://127.0.0.1:{server.server_address[1]}", "null"):
        status, body, _, _ = _ask(server, "GET", "/patients", headers={"Origin": origin})
        assert status == 403 and body["error"] == http.BROWSER, origin
    status, _, _, _ = _ask(server, "POST", f"/patients/{BREAST}/tools/search", {"text": "CT"},
                           {"Origin": "http://evil.example"})
    assert status == 403


@pytest.mark.parametrize("header", http.PROXY_HEADERS)
def test_a_proxied_request_without_a_token_is_refused(site, header):
    _, server, _ = site
    status, body, _, _ = _ask(server, "GET", "/patients", headers={header: "127.0.0.1"})
    assert status == 403 and body["error"] == http.PROXIED and "--remote-only" in body["error"]


def test_a_proxied_request_is_remote(locked):
    server, _ = locked
    auth = {"Authorization": f"Bearer {TOKEN}"}
    _, body, _, _ = _ask(server, "GET", "/patients", headers=auth)
    assert LOCAL in [r["id"] for r in body["patients"]]  # loopback peer, no proxy header
    _, body, _, _ = _ask(server, "GET", "/patients", headers={**auth, "Via": "1.1 proxy"})
    assert LOCAL not in [r["id"] for r in body["patients"]]
    status, body, _, _ = _ask(server, "GET", f"/patients/{LOCAL}/tools/profile",
                              headers={**auth, "X-Forwarded-For": "127.0.0.1"})
    assert status == 403 and body["refused"] == "local"


def test_remote_only(tmp_path, monkeypatch, capsys):
    store = _store(tmp_path / "store")
    with pytest.raises(ValueError, match="remote-only"):
        http.make_server(store, "127.0.0.1", 0, remote_only=True)
    with pytest.raises(ValueError, match="ASCII"):
        http.make_server(store, "127.0.0.1", 0, token="töken")
    monkeypatch.delenv("TUMORKIT_TOKEN", raising=False)
    assert cli.main(["http", "--home", str(store.root), "--port", "0", "--remote-only"]) == 2
    monkeypatch.setenv("TUMORKIT_SERVE_REMOTE", "1")
    assert cli.main(["http", "--home", str(store.root), "--port", "0"]) == 2
    assert "remote-only" in capsys.readouterr().err
    server, _ = _start_remote_only(store)
    try:
        assert _ask(server, "GET", "/patients")[0] == 401  # a loopback caller needs the token
        auth = {"Authorization": f"Bearer {TOKEN}"}
        public = {"Host": "kit.example.org"}  # as a proxy passes the public Host upstream
        assert _ask(server, "GET", "/health", headers={**public, **auth})[0] == 200
        assert _ask(server, "GET", "/health", headers=public)[0] == 401
        assert _ask(server, "GET", "/health", headers={**public, **auth,
                                                       "Origin": "https://kit.example.org"})[0] \
            == 403  # Origin is refused under the switch too
        _, body, _, _ = _ask(server, "GET", "/patients", headers=auth)
        assert LOCAL not in [r["id"] for r in body["patients"]]
        assert body["left_out"]["local"] == 1
        status, body, _, _ = _ask(server, "GET", f"/patients/{LOCAL}/tools/profile",
                                  headers=auth)
        assert status == 403 and body["error"] == serve.LOCAL_REMOTE
    finally:
        server.shutdown()
        server.server_close()


def _start_remote_only(store):
    logs = []
    server = http.make_server(store, "127.0.0.1", 0, token=TOKEN, log=logs.append,
                              remote_only=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, logs


def test_a_handler_failure_is_a_json_500_and_one_log_line(tmp_path, monkeypatch, capfd):
    store = _store(tmp_path / "store")
    server, logs = _start(store)

    def boom(*args, **kwargs):
        raise RuntimeError("a synthetic failure")

    monkeypatch.setattr(serve, "patients", boom)
    try:
        capfd.readouterr()
        status, body, _, _ = _ask(server, "GET", "/patients")
        assert (status, body) == (500, {"error": "the server failed on this request",
                                        "status": 500})
        assert _ask(server, "GET", "/health")[0] == 200  # the server goes on
    finally:
        server.shutdown()
        server.server_close()
    assert logs == ["other - 500", "GET /health 200"]
    out, err = capfd.readouterr()
    assert out == "" and err == ""


def test_a_refusal_is_read_whole_after_a_body(site, locked):
    _, server, _ = site
    body = b'{"text": "' + b"x" * 30000 + b'"}'
    for path in ("/health", "/nope"):
        status, answer = _raw(server, f"POST {path} HTTP/1.1\r\n{_host(server)}Content-Length: "
                                      f"{len(body)}\r\n\r\n".encode() + body)
        assert status in (404, 405) and answer["status"] == status, path
    locked_server, _ = locked
    status, answer = _raw(locked_server, f"POST /patients/{BREAST}/tools/search HTTP/1.1\r\n"
                                         f"{_host(locked_server)}Content-Length: {len(body)}"
                                         "\r\n\r\n".encode() + body)
    assert status == 401 and answer["status"] == 401


def test_the_docs_example_is_a_real_answer(tmp_path):
    store = Store(tmp_path)
    synthetic.write(store)
    doc = (Path(__file__).resolve().parents[1] / "docs" / "serve.md").read_text(encoding="utf-8")
    shown = json.loads(re.search(r"```json\n(.*?)```", doc, re.DOTALL).group(1))
    assert shown == serve.patients(store, remote=False)
    summary = tools.call(store.load(BREAST), "compare_versions", {"a": 1, "b": 3})["summary"]
    assert " ".join(summary.split()) in " ".join(doc.split())
