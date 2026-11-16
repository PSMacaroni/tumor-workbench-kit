# Using the kit at a hackathon

The kit exists so that a cancer data project does not start from nothing. Most events have a
rule about work done before the event, and the kit is work done before the event. Read this
before the first commit of an entry, and read the event's own rules page on day one: rules
change between editions.

## The rule to find first

Look in the event's rules for how it treats earlier work. Rules read on 2026-11-16 fall into
three families:

| Family | Typical wording | Where it is common | What it means for the kit |
|---|---|---|---|
| Earlier work allowed if updated and explained | an existing project must be significantly updated during the event, and the entry says how | sponsor events hosted on Devpost (cloud and model vendors) | Usable with disclosure. Say what existed before and what was built during the event. |
| New work only, libraries allowed | no work on the project before the event; public frameworks and libraries may be used if credited; many copies also forbid writing code beforehand and open-sourcing it only to use it at the event | student hackathons that follow Major League Hacking's rules | A grey zone. The kit passes only as a general public library with a life of its own. Ask the organizers in writing. |
| From scratch | every project starts at the event | some model vendors' own hackathons | Ask in writing first. A general dependency may be fine; an entry whose core is the kit is not. |

If the rule is unclear, ask the organizers in writing before relying on the kit, and keep their
answer: a link to the kit's public release, its date and license, and one sentence saying it is
used as a pinned dependency, credited in the README and the demo, with all entry code written
during the event. If the rule forbids it, use only the ideas (`docs/architecture.md`) and write
the code fresh.

## What makes the kit a library and not a pre-built entry

Organizers look at the same few things:

- **Public before the event, for everyone.** A tagged release, well before the start date. A
  private repository, or one published the week before, does not count.
- **Not written for one event.** Documentation for general use and a history of its own.
- **General, not project-specific.** A library and a starter are accepted almost everywhere;
  code, designs or assets made for the entry are not. The deeper the kit's workbenches go, the
  more of an entry's judged depth exists before the event: fine under the first family with
  disclosure, a risk under the other two.
- **Credited where judges look.** In the README, in the submission text, and in the demo.
- **Only new work scores.** Where the kit is allowed it still earns nothing by itself. The
  score comes from what is built at the event.

## At the event

- Start the entry in a new repository at the start time. Install the kit as a pinned
  dependency; never copy its files in. Commit often: organizers check first-commit dates, and
  a repository with one large commit is presumed to be earlier work.
- Write the disclosure before any code, in the entry's own words:
  - that it uses the Tumor Workbench Kit, a library written before the event, with a link;
  - which parts come from the kit (the patient file, the intake routes, the timeline, the
    workbench frame, any workbench used as it is) and which were built during the event (the
    entry's own workbenches, models, data work and screens);
  - that the kit adapts parts of MuFFLe++ under the MIT license (`NOTICE.md`);
  - which AI coding assistants were used, if the event asks. The kit itself was written with
    Claude Code, and its commits say which model wrote what.
- Check the license and access terms of every data set and model the entry will use. Nothing in
  the kit carries data, so every source is a fresh decision.
- Keep the kit's labels: every finding observed, model inference or hypothesis; every threshold
  with its source; synthetic data marked synthetic. Judges with a clinical background look for
  exactly this.
- Put a hard cap on any paid API before the first call.
- Spend the event on what is judged: one named user and what they need to decide, one deep
  workbench or model for the event's data with honest baselines, and a demo a judge can follow
  without running the app.

## What the kit is not

A finished product to rename and submit. The depth an entry is judged on (an analysis of the
event's data, a model with honest baselines, the screens for its user) is the entry's own work.
`docs/roadmap.md` says what the kit holds and what an entry still builds.
