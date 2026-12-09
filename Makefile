SHELL := /bin/bash
PYTHON := .venv/bin/python
UV ?= uv
SCC_VERSION := 4.1.0
SCC_TGZ_SHA256 := c7328436d3027f4357d3d7853f7dc3ac2bbcb4ca08f1adad91a27c593884079b
export SOURCE_DATE_EPOCH := 1704067200
export PYTHONHASHSEED := 0
WAVE ?= 1
WORKERS ?= 8

.PHONY: all bootstrap doctor test registry-check discover plan-fetch fetch ingest process measure review package report verify verify-fetch trackb reproduce clean-state

all: registry-check process measure package report verify

bootstrap: .venv/bin/python .tools/bin/scc
	$(UV) pip install --python $(PYTHON) -e '.[test]'

.venv/bin/python:
	uv venv .venv --python 3.12
	$(UV) pip install --python $(PYTHON) -r requirements.lock

.tools/bin/scc:
	mkdir -p .tools/bin .tools/cache
	curl -fsSL "https://github.com/boyter/scc/releases/download/v$(SCC_VERSION)/scc_Linux_x86_64.tar.gz" -o .tools/cache/scc.tgz
	echo "$(SCC_TGZ_SHA256)  .tools/cache/scc.tgz" | sha256sum -c -
	tar -xzf .tools/cache/scc.tgz -C .tools/bin scc
	.tools/bin/scc --version

doctor: bootstrap
	PATH="$(CURDIR)/.tools/bin:$$PATH" $(PYTHON) -m pipeline.cli doctor

test: bootstrap
	PATH="$(CURDIR)/.tools/bin:$$PATH" $(PYTHON) -m pytest

registry-check: bootstrap
	$(PYTHON) -m pipeline.cli registry-check

discover: bootstrap
	$(PYTHON) -m pipeline.cli discover

plan-fetch: bootstrap
	$(PYTHON) -m pipeline.cli plan-fetch --wave $(WAVE)

fetch: bootstrap
	$(PYTHON) -m pipeline.cli fetch --wave $(WAVE)

ingest: fetch

process: bootstrap
	PATH="$(CURDIR)/.tools/bin:$$PATH" $(PYTHON) -m pipeline.cli process --workers $(WORKERS)

measure: bootstrap
	PATH="$(CURDIR)/.tools/bin:$$PATH" $(PYTHON) -m pipeline.cli measure

review: bootstrap
	$(PYTHON) -m pipeline.cli review

package: bootstrap
	$(PYTHON) -m pipeline.cli package

report: bootstrap
	$(PYTHON) -m pipeline.cli report

verify: bootstrap
	PATH="$(CURDIR)/.tools/bin:$$PATH" $(PYTHON) -m pipeline.cli verify

verify-fetch: bootstrap
	$(PYTHON) -m pipeline.cli verify-fetch

trackb: bootstrap
	$(PYTHON) -m pipeline.cli trackb-check

reproduce:
	bash pipeline/reproduce.sh

clean-state:
	@echo "Refusing to delete corpus state automatically. Remove data/work explicitly if intended."
