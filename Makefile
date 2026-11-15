# Run in Linux or WSL2. PY points at a Python with the dev and app extras installed.
PY ?= python
# keep __pycache__ out of the repo folder (it sits inside a notes vault)
export PYTHONDONTWRITEBYTECODE = 1

.PHONY: test lint demo-data app

test:
	$(PY) -m pytest

lint:
	$(PY) -m ruff check .

# write the two synthetic patients into ./workspace (ignored by git)
demo-data:
	$(PY) -m tumorkit.synthetic workspace

app: demo-data
	$(PY) -m streamlit run app/streamlit_app.py
