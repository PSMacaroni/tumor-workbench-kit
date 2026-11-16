"""The agent safety layer: what lets a language model work over one patient file safely.

* ``tools``: the tools a model may call over a file (plain JSON in and out, a JSON Schema each);
* ``budget``: a hard spending cap, checked with the worst case before every call;
* ``grounding``: a check that each sentence of a note states only what the tools returned;
* ``chain``: each sentence linked to the entries and findings behind it, with their labels;
* ``note``: the loop that writes a note through all of the above, and a scripted client.

No vendor client ships here; ``note.Client`` is the small protocol one implements (docs/agent.md).
"""
