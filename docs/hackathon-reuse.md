# Using the kit at a hackathon

The kit exists so that a cancer data project does not start from nothing. Most events have a
rule about work done before the event, and the kit is work done before the event. Read this
before the first commit of an entry.

## The rule to find first

Look in the event's rules for how it treats earlier work. Three patterns are common:

1. **New work only, libraries allowed.** The entry must be created inside the event window, and
   open-source libraries may be used if credited. The kit is then a library: install it, credit
   it, and build the entry's own content on top. Do not copy kit files into the entry and present
   them as written during the event.
2. **Earlier work allowed if disclosed and significantly updated.** Say plainly what existed
   before and what was built during the event.
3. **No rule, or an unclear one.** Ask the organizers in writing before relying on the kit, and
   keep their answer.

If the rule forbids it, use only the ideas (`docs/architecture.md`) and write the code fresh.

## What to write in the entry

In the README and in the submission text, in the entry's own words:

- that it uses the Tumor Workbench Kit, a library written before the event, with a link;
- which parts come from the kit (the patient file, the intake routes, the timeline, the
  workbench frame) and which were built during the event (the entry's own workbenches, models,
  data work and screens);
- that the kit adapts parts of MuFFLe++ under the MIT license (`NOTICE.md`);
- which AI coding assistants were used, if the event asks. The kit itself was written with
  Claude Code, and its commits say which model wrote what.

## Day one

- Read the rule and write the disclosure sentence before any code.
- Check the license and access terms of every data set and model the entry will use. Nothing in
  the kit carries data, so every source is a fresh decision.
- Keep the kit's labels: every finding observed, model inference or hypothesis; every threshold
  with its source; synthetic data marked synthetic. Judges with a clinical background look for
  exactly this.
- Put a hard cap on any paid API before the first call.

## What the kit is not

A finished product to rename and submit. Its workbenches are general starters. The depth an
entry is judged on (a slide analysis, a scan analysis, a model with honest baselines) is the
entry's own work. `docs/backlog.md` lists deep parts of MuFFLe++ that can be lifted next, each
with the same disclosure duty.
