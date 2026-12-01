"""The MCP door through ``handle``: a handshake session (2025-11-25) and stateless requests
(2026-07-28), the tool list, a local file refused, every kind of bad message; one real
subprocess over stdio."""

import io
import json
import re
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from tumorkit import serve, synthetic
from tumorkit.agent import tools
from tumorkit.serve import mcp
from tumorkit.store import Store

BREAST, CRC, LOCAL = "SYN-BREAST-001", "SYN-CRC-001", "LOCAL-1"
REPO = Path(__file__).resolve().parents[1]
META = {mcp.VERSION_KEY: mcp.MODERN, mcp.CAPS_KEY: {},
        "io.modelcontextprotocol/clientInfo": {"name": "test-client", "version": "0"}}


@pytest.fixture(scope="module")
def store(tmp_path_factory):
    s = Store(tmp_path_factory.mktemp("store"))
    synthetic.write(s)
    s.save(replace(s.load(CRC), id=LOCAL, kind="local"))
    (s.root / "broken.json").write_text("{ not json", encoding="utf-8")
    return s


def _req(id_, method, params=None):
    return {"jsonrpc": "2.0", "id": id_, "method": method, **({"params": params}
                                                              if params is not None else {})}


def _call(name, arguments, meta=None):
    return {"name": name, "arguments": arguments, **({"_meta": meta} if meta else {})}


def _session(store):
    session = {}
    out = mcp.handle(_req(1, "initialize", {"protocolVersion": "2025-11-25", "capabilities": {},
                                            "clientInfo": {"name": "t", "version": "0"}}),
                     store, session)
    assert mcp.handle({"jsonrpc": "2.0", "method": "notifications/initialized"},
                      store, session) is None
    return session, out


def test_a_whole_session(store):
    session, out = _session(store)
    result = out["result"]
    assert out["id"] == 1 and result["protocolVersion"] == mcp.LEGACY
    assert result["serverInfo"]["name"] == "tumorkit" and result["capabilities"] == {"tools": {}}
    listed = mcp.handle(_req(2, "tools/list"), store, session)["result"]["tools"]
    assert [t["name"] for t in listed] == ["list_patients", *tools.TOOLS]
    got = mcp.handle(_req(3, "tools/call", _call("list_patients", {})), store, session)["result"]
    rows = got["structuredContent"]
    assert [r["id"] for r in rows["patients"]] == [BREAST, CRC]
    assert rows["left_out"] == {"unreadable": 1, "local": 1}
    assert rows["note"] == serve.LOCAL_MCP and got["isError"] is False
    got = mcp.handle(_req(4, "tools/call", _call("findings", {"patient": BREAST})),
                     store, session)["result"]
    expected = tools.call(store.load(BREAST), "findings", {})
    assert got["structuredContent"] == expected and expected["findings"]
    assert json.loads(got["content"][0]["text"]) == expected and got["content"][0]["type"] == "text"
    assert mcp.handle(_req(5, "ping"), store, session) == {"jsonrpc": "2.0", "id": 5, "result": {}}


@pytest.mark.parametrize("name", list(tools.TOOLS))
def test_every_tool_equals_tools_call(store, name):
    session, _ = _session(store)
    args = {"entry": {"id": "e0003"}, "compare_versions": {"a": 1, "b": 3},
            "search": {"text": "CT"}}.get(name, {})
    got = mcp.handle(_req(9, "tools/call", _call(name, {"patient": BREAST, **args})),
                     store, session)["result"]
    assert got["structuredContent"] == tools.call(store.load(BREAST), name, args)


def test_schemas_are_the_registrys_plus_patient(store):
    listed = {t["name"]: t for t in mcp.tool_list()}
    assert listed["list_patients"]["inputSchema"]["properties"] == {}
    for s in tools.schemas():
        t = listed[s["name"]]
        schema = json.loads(json.dumps(t["inputSchema"]))
        assert t["description"] == s["description"]
        assert schema["required"][0] == "patient" and schema["properties"]["patient"]["type"] \
            == "string"
        schema["required"].remove("patient")
        del schema["properties"]["patient"]
        assert schema == s["parameters"]
    assert "patient" not in tools.schemas()[0]["parameters"]["properties"]  # not changed in place


def test_local_unknown_and_bad_arguments_are_tool_errors(store):
    session, _ = _session(store)

    def call(name, arguments):
        return mcp.handle(_req(7, "tools/call", _call(name, arguments)), store, session)["result"]

    got = call("profile", {"patient": LOCAL})
    assert got["isError"] is True
    assert got["structuredContent"] == {"tool": "profile", "error": serve.LOCAL_MCP, "refs": [],
                                        "refused": "local", "patient": LOCAL}
    got = call("profile", {"patient": "P-9999"})
    assert got["isError"] and got["structuredContent"]["refused"] == "unknown"
    assert "P-9999" not in got["content"][0]["text"]
    assert call("profile", {"patient": "broken"})["structuredContent"]["refused"] == "unreadable"
    for arguments in ({"patient": BREAST, "a": "1", "b": 2}, {"patient": 3, "a": 1, "b": 2},
                      {"a": 1, "b": 2}, {"patient": BREAST, "a": 1, "b": 2, "c": 0}):
        got = call("compare_versions", arguments)
        assert got["isError"] is True and got["structuredContent"]["refs"] == [], arguments
    assert call("list_patients", {"patient": BREAST})["isError"] is True


def test_protocol_errors(store):
    session, _ = _session(store)
    assert mcp.answer("{not json", store, session)["error"]["code"] == mcp.PARSE_ERROR
    assert mcp.answer(b"\xff\xfe", store, session)["error"]["code"] == mcp.PARSE_ERROR
    assert mcp.answer('{"x": NaN}', store, session)["error"]["code"] == mcp.PARSE_ERROR
    assert "id" not in mcp.answer("{not json", store, session)
    assert mcp.answer("   \n", store, session) is None
    assert mcp.handle(_req(1, "resources/list"), store, session)["error"]["code"] == \
        mcp.NOT_FOUND
    for bad in ([], "x", 3, {"jsonrpc": "1.0", "id": 1, "method": "ping"},
                {"jsonrpc": "2.0", "id": None, "method": "ping"},
                {"jsonrpc": "2.0", "id": True, "method": "ping"},
                {"jsonrpc": "2.0", "id": 1, "method": 5},
                {"jsonrpc": "2.0", "id": 1, "method": "tools/list", "params": [1]},
                {"jsonrpc": "2.0", "id": 1}):
        assert mcp.handle(bad, store, session)["error"]["code"] == mcp.INVALID_REQUEST, bad
    unknown = mcp.handle(_req(2, "tools/call", _call("delete_file", {})), store, session)
    assert unknown["error"]["code"] == mcp.INVALID_PARAMS
    assert mcp.handle(_req(3, "tools/call", {"name": "profile", "arguments": [1]}),
                      store, session)["error"]["code"] == mcp.INVALID_PARAMS
    assert mcp.handle(_req(4, "initialize", {}), store, {})["error"]["code"] == mcp.INVALID_PARAMS
    assert mcp.handle({"jsonrpc": "2.0", "method": "notifications/cancelled"}, store,
                      session) is None


def test_a_call_before_initialize(store):
    for session in ({}, None):
        for method in ("tools/list", "tools/call"):
            out = mcp.handle(_req(1, method, _call("profile", {"patient": BREAST})), store,
                             session)
            assert out["error"]["code"] == mcp.INVALID_PARAMS
            assert "initialize" in out["error"]["message"]
    assert mcp.handle(_req(2, "ping"), store, {})["result"] == {}


def test_modern_requests_need_no_handshake(store):
    found = mcp.handle(_req("d", "server/discover", {"_meta": META}), store)["result"]
    assert found["resultType"] == "complete" and found["supportedVersions"] == mcp.SUPPORTED
    assert found["capabilities"] == {"tools": {}} and found["_meta"][mcp.SERVER_KEY]["name"]
    listed = mcp.handle(_req(2, "tools/list", {"_meta": META}), store)["result"]
    assert listed["tools"] == mcp.tool_list() and listed["ttlMs"] > 0
    got = mcp.handle(_req(3, "tools/call", _call("alerts", {"patient": BREAST}, META)),
                     store)["result"]
    assert got["resultType"] == "complete"
    assert got["structuredContent"] == tools.call(store.load(BREAST), "alerts", {})
    old = mcp.handle(_req(4, "tools/list", {"_meta": {**META, mcp.VERSION_KEY: "1900-01-01"}}),
                     store)["error"]
    assert old["code"] == mcp.UNSUPPORTED_VERSION
    assert old["data"] == {"supported": mcp.SUPPORTED, "requested": "1900-01-01"}
    no_caps = {mcp.VERSION_KEY: mcp.MODERN}
    assert mcp.handle(_req(5, "tools/list", {"_meta": no_caps}), store)["error"]["code"] == \
        mcp.INVALID_PARAMS
    assert mcp.handle(_req(6, "ping", {"_meta": META}), store)["error"]["code"] == mcp.NOT_FOUND


def test_nothing_raises(store):
    odd = [None, {}, {"id": 1}, {"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                                 "params": {"name": "search", "arguments": {"patient": BREAST,
                                                                            "text": "x" * 10**5}}},
           _req(1, "tools/call", {"name": "profile", "arguments": {"patient": "../../etc"}}),
           _req(1, "tools/call", {"name": "profile", "arguments": {"patient": "x" * 10**4}}),
           _req(1, "tools/call", {"name": ["profile"]}),
           _req(1, "tools/list", {"_meta": "x"}), _req(1, "tools/list", {"_meta": {mcp.VERSION_KEY:
                                                                                  [1]}}),
           _req(1, "initialize", {"protocolVersion": "2026-07-28"}), _req(10**30, "ping")]
    for message in odd:
        out = mcp.handle(message, store, {"version": mcp.LEGACY})
        assert out is None or out["jsonrpc"] == "2.0"
        json.dumps(out, allow_nan=False)
    for line in ("", "[]", "null", "1e999", '"x"', "{" * 100000, "\x00", "{}" * 3):
        out = mcp.answer(line, store, {})
        assert out is None or "error" in out, line[:20]


def test_the_loop_refuses_a_long_line_and_ends_at_eof(store):
    long_line = b'{"a": "' + b"x" * (serve.MAX_BODY + 10) + b'"}\n'
    ping = json.dumps(_req(1, "ping")).encode() + b"\n"
    out = io.BytesIO()
    mcp.serve_stdio(store, io.BytesIO(long_line + ping), out, log=lambda _: None)
    replies = [json.loads(x) for x in out.getvalue().splitlines()]
    assert replies[0]["error"]["code"] == mcp.INVALID_REQUEST
    assert replies[1] == {"jsonrpc": "2.0", "id": 1, "result": {}}
    out = io.BytesIO()
    mcp.serve_stdio(store, io.BytesIO(b""), out, log=lambda _: None)
    assert out.getvalue() == b""


def test_a_real_subprocess(store):
    lines = [_req(1, "initialize", {"protocolVersion": mcp.LEGACY, "capabilities": {},
                                    "clientInfo": {"name": "t", "version": "0"}}),
             {"jsonrpc": "2.0", "method": "notifications/initialized"},
             _req(2, "tools/list"),
             _req(3, "tools/call", _call("profile", {"patient": CRC}))]
    sent = "".join(json.dumps(x) + "\n" for x in lines)
    done = subprocess.run([sys.executable, "-B", "-m", "tumorkit.serve", "mcp", "--home",
                           str(store.root)], input=sent.encode(), capture_output=True,
                          cwd=REPO, timeout=300, check=False)
    assert done.returncode == 0, done.stderr.decode()[-500:]
    replies = [json.loads(x) for x in done.stdout.decode("ascii").splitlines()]
    assert [r["id"] for r in replies] == [1, 2, 3]
    assert replies[0]["result"]["protocolVersion"] == mcp.LEGACY
    assert len(replies[1]["result"]["tools"]) == len(tools.TOOLS) + 1
    assert replies[2]["result"]["structuredContent"] == tools.call(store.load(CRC), "profile", {})
    assert b"tumorkit MCP server" in done.stderr


def test_no_registry_tool_has_its_own_patient_argument():
    """The doors add ``patient``; a registry tool with one of its own would be taken over."""
    for s in tools.schemas():
        assert "patient" not in s["parameters"].get("properties", {}), s["name"]


def test_the_patient_argument_is_the_stores_id_rule():
    pattern = re.compile(mcp.PATIENT["pattern"])
    for good in (BREAST, "P-0001", "a" * 64):
        assert pattern.search(good), good
    for bad in ("", "..", "../x", "a" * 65, "-x", "a b"):
        assert not pattern.search(bad), bad


def test_a_stateless_request_for_2025_11_25_is_told_to_initialize(store):
    meta = {**META, mcp.VERSION_KEY: mcp.LEGACY}
    error = mcp.handle(_req(1, "tools/list", {"_meta": meta}), store)["error"]
    assert error["code"] == mcp.UNSUPPORTED_VERSION
    assert "initialize only" in error["message"] and mcp.LEGACY in error["message"]
