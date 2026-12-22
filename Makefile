PY := .venv/bin/python

.PHONY: setup test notebooks serve build clean

setup:            ## create the virtual environment and install dependencies
	uv venv --python 3.12
	uv pip install -r pyproject.toml

test:             ## run every script in modules/*/code (each one self-checks against analytic results)
	.venv/bin/pytest -q

notebooks:        ## convert every script to a Jupyter notebook alongside it
	.venv/bin/jupytext --update --to ipynb modules/*/code/*.py

serve:            ## browse the curriculum with rendered mathematics at http://127.0.0.1:8000
	$(PY) tools/make_nav.py
	.venv/bin/mkdocs serve

build:            ## build the static site into site/
	$(PY) tools/make_nav.py
	.venv/bin/mkdocs build

clean:
	rm -rf site modules/*/code/*.ipynb
