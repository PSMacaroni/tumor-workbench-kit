"""Write a case note through the safety layer: the model calls tools over one file, every call is
reserved against the spending cap first, and a sentence is withheld when a date, value, name,
quote or link in it is not found in what the tools returned, when it recommends, or when it gives
itself an evidence label that what it cites does not carry (``grounding`` says what this
checks and what it does not).

A client is anything with ``complete(messages, tools) -> {"text", "tool_calls", "usage"}`` and a
``remote`` attribute. ``ScriptedClient`` replays saved answers, so tests and demos run offline;
a client for a real service (a later wave) must cap each reply at ``MAX_OUTPUT_TOKENS``, since the
worst case reserved before each call assumes it.

Messages are vendor-neutral: ``{"role": "system" | "user" | "assistant" | "tool", "content"}``,
an assistant turn with ``tool_calls`` (``[{"name", "args"}]``) and one tool turn with ``name``
per call run, in order. A notice from the loop (tool calls not run) is a user turn.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol

from tumorkit.agent import chain, grounding, tools
from tumorkit.agent.budget import Budget, OverBudget
from tumorkit.model import PatientFile

SYSTEM = (
    "You write a short case note about one patient file for a clinician. You cannot see the "
    "file: call the tools to read it. State only what the tools return: dates, values with their "
    "units, gene and variant names exactly as given. State the value, not 'high', 'low', "
    "'positive' or 'negative', for anything that is not a gene or a marker name the record "
    "uses. Never recommend a treatment or a test; the "
    "clinician decides. When you have what you need, reply with the "
    "note as plain sentences and no tool calls.")
MAX_OUTPUT_TOKENS = 4096    # the worst case reserved before each call assumes no longer reply
CHARS_PER_TOKEN = 2         # tokenizers average about 4 characters a token; 2 overestimates
MAX_CALLS_PER_STEP = 8      # tool calls past this in one answer are not run
SCRIPTS = Path(__file__).resolve().parents[1] / "examples" / "notes"
REMOTE_OK = ("synthetic", "public")  # the file kinds a remote client may be sent


class Client(Protocol):
    remote: bool  # True for anything that sends data to a service

    def complete(self, messages: list[dict], tools: list[dict]) -> dict: ...


class ScriptedClient:
    """Replays a saved list of answers, one per call; after the last, an empty answer."""
    remote = False

    def __init__(self, script: list[dict]):
        self.script, self.calls = list(script), 0

    def complete(self, messages: list[dict], tools: list[dict]) -> dict:
        self.calls += 1
        if self.calls > len(self.script):
            return {"text": "", "tool_calls": [], "usage": {"input_tokens": 0,
                                                            "output_tokens": 0}}
        return json.loads(json.dumps(self.script[self.calls - 1]))


@dataclass(frozen=True)
class Note:
    text: str = ""                                  # the supported sentences, one a line
    sentences: list = field(default_factory=list)   # supported ones: grounding plus chain
    withheld: list = field(default_factory=list)    # [{"sentence", "why"}]
    spend_usd: float = 0.0
    steps: int = 0                                  # calls made to the client
    stopped: str = ""                               # why the run stopped early; "" if it did not


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) and x >= 0


def _cost(usage, price) -> float | None:
    """What a reply cost by its usage, or None when the usage is not two token counts."""
    if not isinstance(usage, dict):
        return None
    n_in, n_out = usage.get("input_tokens"), usage.get("output_tokens")
    if not all(isinstance(n, int) and not isinstance(n, bool) and n >= 0 for n in (n_in, n_out)):
        return None
    return (n_in * price[0] + n_out * price[1]) / 1e6


def _calls(answer) -> list | None:
    """The answer's tool calls, or None when the answer is not in the protocol's shape."""
    if not isinstance(answer, dict) or not isinstance(answer.get("text", ""), str):
        return None
    calls = answer.get("tool_calls") or []
    if not isinstance(calls, list) or not all(isinstance(c, dict) for c in calls):
        return None
    return calls


def write(file: PatientFile, client: Client, budget: Budget, *, price,
          max_steps: int = 8) -> Note:
    """A note on ``file`` by ``client``. ``price`` is dollars per million (input, output)
    tokens. Sends only synthetic or public files to a remote client; stops before a call that
    could pass the cap, after ``max_steps`` calls, when an answer is not in the protocol's
    shape, or when a call cannot be recorded in the ledger (counted at its worst case)."""
    if file.kind not in REMOTE_OK and getattr(client, "remote", True):
        return Note(stopped=f"this file holds {str(file.kind)[:40]} data and the client sends "
                            "data to a service; only synthetic or public files go to a remote "
                            "client")
    if not (isinstance(price, (list, tuple)) and len(price) == 2 and all(map(_finite, price))):
        return Note(stopped="price: two finite amounts (input, output) per million tokens")
    schemas = tools.schemas()
    messages = [{"role": "system", "content": SYSTEM},
                {"role": "user", "content": f"Patient file {file.id}: {file.cancer} cancer, "
                                            f"{file.kind} data. Write the case note."}]
    results, spend, steps, text, stopped = [], 0.0, 0, "", ""
    while not stopped:
        if steps >= max_steps:
            stopped = f"no note after {max_steps} calls"
            break
        chars = len(json.dumps([messages, schemas]))
        worst = (math.ceil(chars / CHARS_PER_TOKEN) * price[0]
                 + MAX_OUTPUT_TOKENS * price[1]) / 1e6
        try:
            token = budget.reserve(worst)
        except OverBudget as err:
            stopped = f"stopped before call {steps + 1}: {err}"
            break
        steps += 1
        try:
            answer = client.complete(messages, schemas)
        except Exception as err:  # noqa: BLE001  any client's failure; the call may have run
            answer, stopped = None, f"the client failed on call {steps} ({type(err).__name__})"
        cost = _cost(answer.get("usage") if isinstance(answer, dict) else None, price)
        cost = worst if cost is None else cost  # usage unknown, or a failure: the worst case
        spend += cost
        try:
            budget.settle(token, cost)
        except (OverBudget, ValueError) as err:  # the hold stays in the ledger: worst case
            spend += worst - cost
            stopped = stopped or f"call {steps} could not be recorded in the ledger: {err}"
        if stopped:
            break
        calls = _calls(answer)
        if calls is None:
            stopped = f"answer {steps} is not in the client protocol's shape"
        elif cost > worst + 1e-12:
            stopped = f"call {steps} cost more than its worst case"
        elif calls:
            run = calls[:MAX_CALLS_PER_STEP]
            messages.append({"role": "assistant", "content": answer.get("text", ""),
                             "tool_calls": run})
            for c in run:
                result = tools.call(file, c.get("name"), c.get("args", {}))
                messages.append({"role": "tool", "name": result["tool"],
                                 "content": json.dumps(result)})
                if "error" not in result:
                    results.append(result)
            if len(calls) > len(run):
                messages.append({"role": "user", "content": (
                    f"{len(calls) - len(run)} tool calls past the first {MAX_CALLS_PER_STEP} "
                    "in one answer were not run.")})
        else:
            text = answer.get("text", "")
            if not text.strip():
                stopped = "the client returned neither tool calls nor a note"
            break
    return _finish(text, results, round(spend, 6), steps, stopped)


def _finish(text: str, results: list, spend: float, steps: int, stopped: str) -> Note:
    kept, withheld = [], []
    checks, chains = grounding.check(text, results), chain.link(text, results)
    for check, links in zip(checks, chains, strict=True):  # both split by grounding.sentences
        why = []
        if check["missing"]:
            why.append("not in the tool results: " + ", ".join(check["missing"]))
        if check["recommends"]:
            why.append("recommends: " + ", ".join(check["recommends"]))
        if check["unpaired"]:
            why.append("states a status with no name to look it up by: "
                       + ", ".join(check["unpaired"]))
        stated = grounding.labels(check["sentence"])
        cited = {r["evidence"] for r in links["refs"]}
        if stated and not stated <= cited:
            why.append(f"it calls itself {', '.join(sorted(stated))}; what it cites is "
                       f"{', '.join(sorted(cited)) or 'nothing'}")
        if why:
            withheld.append({"sentence": check["sentence"], "why": "; ".join(why)})
        else:
            kept.append({**check, **links})
    return Note("\n".join(s["sentence"] for s in kept), kept, withheld, spend, steps, stopped)


def script_for(file: PatientFile) -> dict | None:
    """The saved conversation for a synthetic file (``SCRIPTS/<id>.json``), or None. A script
    that cannot be read raises ValueError."""
    path = SCRIPTS / f"{file.id}.json"
    if file.kind != "synthetic" or not path.is_file():
        return None
    try:
        script = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as err:
        raise ValueError(f"{path.name}: cannot be read ({type(err).__name__})") from None
    ok = (isinstance(script, dict) and script.get("patient") == file.id
          and isinstance(script.get("answers"), list) and _finite(script.get("cap_usd"))
          and isinstance(script.get("price_per_m"), list))
    if not ok:
        raise ValueError(f"{path.name}: needs patient, answers, cap_usd and price_per_m")
    return script
