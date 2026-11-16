# Run in Linux or WSL2. PY points at a Python with the dev and app extras installed.
PY ?= python
# keep __pycache__ out of the repo folder (it sits inside a notes vault)
export PYTHONDONTWRITEBYTECODE = 1

.PHONY: test lint demo-data app

test:
	$(PY) -m pytest

lint:
	$(PY) -m ruff check .

# write the synthetic patients not yet in ./workspace (ignored by git); the others are kept.
# `$(PY) -m tumorkit.synthetic workspace --force` writes them all again
demo-data:
	$(PY) -m tumorkit.synthetic workspace

# an empty store gets the synthetic patients when the app starts
app:
	$(PY) -m streamlit run app/streamlit_app.py
