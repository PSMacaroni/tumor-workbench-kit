# Tumor Workbench Kit

A starting point for cancer data apps: a patient file that is saved and versioned, ten ways to
put patient information into it, a timeline that compares versions, and a workbench for each kind
of test. It is a small Python library (`tumorkit`) with a demo app.

The idea it serves: an app made of several workbenches, each a deep analysis of one kind of tumor
data, that is useful for one test in the moment and for following one patient over time. The kit
is the part of that idea that is the same for every cancer. A project adds its own content on
top.

> For research and teaching, with **public or synthetic data only**. It is not a clinical system
> or a medical device. See [docs/privacy.md](docs/privacy.md).

## What is in it

- **A patient file** (`tumorkit.model`, `tumorkit.store`): dated entries and numbered versions,
  one JSON file per patient. Files are never changed in place; a wrong entry is withdrawn, not
  deleted; `file.at(n)` gives the file as it was at any version.
- **Ten ways in** (`tumorkit.intake`): lab values as CSV, sequencing as VCF or MAF, reports and
  notes as text or PDF, radiology reports, FHIR records, typed forms, DICOM headers, images, a
  CSV of treatments and events, and a whole patient file as JSON. Each one checks its input,
  keeps what it can use and lists what it refused with the reason.
- **One patient over time** (`tumorkit.timeline`): an ordered timeline, and a comparison of any
  two versions: what was added, what was withdrawn, which findings changed, which alerts were
  raised or cleared.
- **A workbench per test type** (`tumorkit.workbench`): labs, sequencing, documents and imaging,
  each a set of plain functions of a file. They are general starters, built so the next one is
  one module and one page.
- **Labels that cannot be skipped**: every finding is observed, a model inference or a
  hypothesis; every threshold names its source (a guideline, the literature, a calibration or a
  placeholder); synthetic data says it is synthetic.
- **A demo app** (`app/`, Streamlit) and **two synthetic patients** written by hand, one breast
  and one colorectal, that show all of it.

## Quick start

Linux or WSL2, Python 3.10 or later:

```bash
python -m venv .venv && . .venv/bin/activate
pip install -e ".[app,dev]"
make test
make app
```

`make app` opens the app on the patient files in `./workspace` (or `$TUMORKIT_HOME`). An empty
folder gets the two synthetic patients on the first start; after that, what is imported or
withdrawn in them is kept. `python -m tumorkit.synthetic workspace --force` writes them again as
the stories tell them.

The library on its own needs nothing but Python:

```python
from tumorkit.intake import ingest, labs_csv
from tumorkit.store import Store
from tumorkit.timeline import all_alerts

store = Store("workspace")
file = store.new("Example patient", "breast")
result = labs_csv.read(open("labs.csv", "rb").read(), filename="labs.csv", file=file)
file, already_there = ingest(file, result, "Lab results imported", store=store)
store.save(file)

for row in result.rejected:
    print(row.what, row.reason)
for alert in all_alerts(file):
    print(alert.what, "|", alert.evidence, "|", alert.rule)
```

## Where to read next

| To | Read |
|---|---|
| see how the parts fit | [docs/architecture.md](docs/architecture.md) |
| add a way to put information in | [docs/adding-a-route.md](docs/adding-a-route.md) |
| add a test type | [docs/adding-a-workbench.md](docs/adding-a-workbench.md) |
| use it at a hackathon | [docs/hackathon-reuse.md](docs/hackathon-reuse.md) |
| know what it does and does not do with personal data | [docs/privacy.md](docs/privacy.md) |
| see what is left out and what to lift next | [docs/backlog.md](docs/backlog.md) |

## Where it comes from

The kit grew out of MuFFLe++, a breast cancer project built for a hackathon in October 2026
(<https://github.com/ps131-cell/muffle-plus-plus>, MIT). Four intake routes and the text
comparison are adapted from it; [NOTICE.md](NOTICE.md) lists the files. The rest was written
fresh. The code was written with Claude Code; each commit names the model that wrote it.

## Status

Version 0.1. Built and tested on Python 3.14 (WSL2, everything) and Python 3.12 (Windows, the
library without the app). Python 3.10 is the stated floor and is checked by CI once the repo has
a remote.

## License

MIT. See [LICENSE](LICENSE).
