"""The note loop: a scripted run end to end, the cap checked before each call, unsupported
sentences withheld, and scripts that misbehave stop cleanly."""

from dataclasses import replace

import pytest

from tumorkit import synthetic
from tumorkit.agent import note
from tumorkit.agent.budget import Budget, OverBudget

FILES = {f.id: f for f in synthetic.build()}
PRICE = (3.0, 15.0)
CALL = {"text": "", "tool_calls": [{"name": "timeline", "args": {}}],
        "usage": {"input_tokens": 1000, "output_tokens": 20}}


def answer(text):
    return {"text": text, "tool_calls": [], "usage": {"input_tokens": 2000, "output_tokens": 50}}


def budget(tmp_path, cap=1.0):
    return Budget(tmp_path / "ledger.sqlite", cap)


@pytest.mark.parametrize("pid", list(FILES))
def test_the_saved_script_runs_end_to_end(tmp_path, pid):
    file = FILES[pid]
    script = note.script_for(file)
    assert script["synthetic"].startswith("Hand-written replay")
    b = budget(tmp_path, script["cap_usd"])
    n = note.write(file, note.ScriptedClient(script["answers"]), b, price=script["price_per_m"])
    assert n.stopped == "" and n.withheld == []
    assert n.steps == len(script["answers"])
    assert len(n.sentences) == len(n.text.splitlines()) >= 5
    assert all(s["supported"] and s["checked"] for s in n.sentences)
    assert sum(bool(s["entries"]) for s in n.sentences) >= 5
    assert n.spend_usd == pytest.approx(b.spent()) and 0 < n.spend_usd < script["cap_usd"]


def test_a_run_that_would_pass_the_cap_stops_before_the_call(tmp_path):
    client = note.ScriptedClient([CALL, answer("CT stable.")])
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path, 0.01), price=PRICE)
    assert client.calls == 0 and n.steps == 0
    assert n.stopped.startswith("stopped before call 1") and n.text == ""


def test_the_cap_stops_a_run_part_way(tmp_path):
    client = note.ScriptedClient([CALL] * 5 + [answer("CT stable.")])
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path, 0.09), price=PRICE)
    assert 0 < client.calls < 6 and n.stopped.startswith(f"stopped before call {n.steps + 1}")
    assert n.spend_usd <= 0.09


def test_an_unsupported_sentence_is_withheld(tmp_path):
    client = note.ScriptedClient([CALL, answer(
        "Tumor sequencing of 2025-06-24 found KRAS p.G12D. CEA was 12 ng/mL on 2025-10-21. "
        "The patient should start FOLFIRI.")])
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path), price=PRICE)
    assert n.text == "Tumor sequencing of 2025-06-24 found KRAS p.G12D."
    assert [w["sentence"] for w in n.withheld] == [
        "CEA was 12 ng/mL on 2025-10-21.", "The patient should start FOLFIRI."]
    assert "12 ng/mL" in n.withheld[0]["why"] and "should start" in n.withheld[1]["why"]


def test_a_sentence_that_labels_itself_against_what_it_cites_is_withheld(tmp_path):
    client = note.ScriptedClient([CALL, answer(
        "Tumor sequencing of 2025-06-24 found KRAS p.G12D, an observed variant. "
        "KRAS p.G12D is a model inference.")])
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path), price=PRICE)
    assert n.text == "Tumor sequencing of 2025-06-24 found KRAS p.G12D, an observed variant."
    assert n.withheld == [{"sentence": "KRAS p.G12D is a model inference.",
                           "why": "it calls itself model inference; what it cites is observed"}]


def test_a_status_with_no_name_is_withheld_with_why(tmp_path):
    client = note.ScriptedClient([CALL, answer("The tumor is triple-negative.")])
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path), price=PRICE)
    assert n.text == "" and n.withheld == [{
        "sentence": "The tumor is triple-negative.",
        "why": "states a status with no name to look it up by: triple-negative"}]


def test_a_long_kind_is_cut_in_the_refusal(tmp_path):
    n = note.write(replace(FILES["SYN-CRC-001"], kind="x" * 500), object(), budget(tmp_path),
                   price=PRICE)
    assert "x" * 40 in n.stopped and "x" * 41 not in n.stopped


def test_tool_calls_past_the_maximum_are_not_run_and_the_model_is_told(tmp_path):
    class Recorder(note.ScriptedClient):
        def complete(self, messages, tools):
            self.seen = [dict(m) for m in messages]
            return super().complete(messages, tools)

    many = {"text": "", "tool_calls": [{"name": "profile", "args": {}}] * 10,
            "usage": {"input_tokens": 10, "output_tokens": 10}}
    client = Recorder([many, answer("CT stable.")])
    note.write(FILES["SYN-CRC-001"], client, budget(tmp_path), price=PRICE)
    tool_turns = [m for m in client.seen if m["role"] == "tool"]
    assert len(tool_turns) == note.MAX_CALLS_PER_STEP  # one per call that was run
    assert all(m["name"] == "profile" for m in tool_turns)
    assert client.seen[-1] == {"role": "user", "content": "2 tool calls past the first 8 in "
                                                          "one answer were not run."}


def test_a_ledger_that_fails_on_settle_stops_with_a_note(tmp_path):
    class Failing(Budget):
        def settle(self, token, actual_usd):
            raise OverBudget("the ledger is busy")

    n = note.write(FILES["SYN-CRC-001"], note.ScriptedClient([CALL]),
                   Failing(tmp_path / "l.sqlite", 1.0), price=PRICE)
    assert n.stopped == "call 1 could not be recorded in the ledger: the ledger is busy"
    assert n.steps == 1 and n.spend_usd > note.MAX_OUTPUT_TOKENS * PRICE[1] / 1e6  # worst case


def test_an_unknown_tool_goes_back_to_the_model_and_grounds_nothing(tmp_path):
    client = note.ScriptedClient([
        {"text": "", "tool_calls": [{"name": "read_everything", "args": {}}],
         "usage": {"input_tokens": 10, "output_tokens": 10}},
        answer("BRCA1 was found.")])
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path), price=PRICE)
    assert n.stopped == "" and n.steps == 2
    assert n.withheld[0]["sentence"] == "BRCA1 was found."


def test_a_script_that_loops_forever_stops_at_max_steps(tmp_path):
    client = note.ScriptedClient([CALL] * 50)
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path), price=PRICE, max_steps=3)
    assert n.steps == 3 and client.calls == 3
    assert n.stopped == "no note after 3 calls" and n.text == ""


@pytest.mark.parametrize("bad", [
    "not a dict", {"text": 5}, {"text": "", "tool_calls": "profile"},
    {"text": "", "tool_calls": ["profile"]}])
def test_an_answer_in_the_wrong_shape_stops_cleanly(tmp_path, bad):
    n = note.write(FILES["SYN-CRC-001"], note.ScriptedClient([bad]), budget(tmp_path),
                   price=PRICE)
    assert "shape" in n.stopped and n.steps == 1


def test_an_empty_script_stops_cleanly(tmp_path):
    n = note.write(FILES["SYN-CRC-001"], note.ScriptedClient([]), budget(tmp_path), price=PRICE)
    assert n.stopped == "the client returned neither tool calls nor a note"


def test_missing_usage_is_charged_at_the_worst_case(tmp_path):
    b = budget(tmp_path)
    n = note.write(FILES["SYN-CRC-001"], note.ScriptedClient([{"text": "CT stable."}]), b,
                   price=PRICE)
    assert n.spend_usd > note.MAX_OUTPUT_TOKENS * PRICE[1] / 1e6


def test_a_client_that_raises_is_charged_and_stops(tmp_path):
    class Broken:
        remote = False

        def complete(self, messages, tools):
            raise ConnectionError("down")

    b = budget(tmp_path)
    n = note.write(FILES["SYN-CRC-001"], Broken(), b, price=PRICE)
    assert n.stopped == "the client failed on call 1 (ConnectionError)"
    assert b.spent() == pytest.approx(n.spend_usd) and n.spend_usd > 0


def test_a_remote_client_never_gets_a_local_file(tmp_path):
    class Remote:
        remote = True
        calls = 0

        def complete(self, messages, tools):
            self.calls += 1
            return answer("CT stable.")

    client, b = Remote(), budget(tmp_path)
    for kind in ("local", "unknown"):  # an allow-list: only synthetic and public go
        n = note.write(replace(FILES["SYN-CRC-001"], kind=kind), client, b, price=PRICE)
        assert client.calls == 0 and n.steps == 0 and f"{kind} data" in n.stopped
    assert b.spent() == 0
    assert note.write(replace(FILES["SYN-CRC-001"], kind="public"), client, b,
                      price=PRICE).steps == 1
    assert note.write(FILES["SYN-CRC-001"], client, b, price=PRICE).steps == 1  # synthetic
    assert client.calls == 2  # public, then synthetic


@pytest.mark.parametrize("price", [(1.0,), (1.0, float("nan")), (-1.0, 1.0), "free"])
def test_a_bad_price_stops_before_any_call(tmp_path, price):
    client = note.ScriptedClient([CALL])
    n = note.write(FILES["SYN-CRC-001"], client, budget(tmp_path), price=price)
    assert client.calls == 0 and n.stopped.startswith("price")


def test_no_script_for_a_file_that_is_not_synthetic():
    assert note.script_for(replace(FILES["SYN-CRC-001"], kind="local")) is None
    assert note.script_for(replace(FILES["SYN-CRC-001"], id="P-0001")) is None
