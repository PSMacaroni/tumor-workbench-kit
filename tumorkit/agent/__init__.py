"""The agent safety layer: what lets a language model work over one patient file safely.

* ``tools``: the tools a model may call over a file (plain JSON in and out, a JSON Schema each);
* ``budget``: a hard spending cap, checked with the worst case before every call;
* ``grounding``: every date, value, name, quote and link in a sentence looked up in what the
  tools returned (it does not check what the sentence says about them);
* ``chain``: each sentence linked to the entries and findings it cites, with their labels;
* ``note``: the loop that writes a note through all of the above, and a scripted client.

No vendor client ships here; ``note.Client`` is the small protocol one implements (docs/agent.md).
"""
