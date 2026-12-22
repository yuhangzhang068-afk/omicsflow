# OmicsFlow — 常用检查入口
# 约定：make check 必须调用借用优先硬指标检查（profile full）。
PYTHON ?= python3
PROFILE ?= full

.PHONY: check borrow precommit release parity test pytest full

borrow:
	$(PYTHON) scripts/borrow_check.py --ledger docs/BORROW_LEDGER.csv --profile $(PROFILE)

parity:
	$(PYTHON) scripts/parity_check.py --self-test

precommit:
	$(PYTHON) scripts/precommit_check.py

release:
	$(PYTHON) scripts/release_check.py

test:
	PYTHONPATH=. .venv/bin/python -m unittest discover -s tests

pytest:
	PYTHONPATH=. .venv-sc/bin/python -m pytest tests/test_scrna.py tests/test_scrna_delivery.py -q

check: precommit release borrow parity
	@echo "make check: OK"

full: check test
	@echo "make full: OK"

.PHONY: accept
accept:
	$(PYTHON) scripts/accept.py $(if $(filter 1,$(QUICK)),--quick)

GUARD ?= $(HOME)/CreativeStudio/bin/resource-guard
.PHONY: doctor-r
doctor-r:
	$(GUARD) run --label omicsflow-doctor-r --need-gb 5 -- python3 -B scripts/omics_volume.py Rscript --vanilla scripts/doctor.R

.PHONY: workflow-smoke
workflow-smoke:
	$(GUARD) run --label omicsflow-workflow-smoke --need-gb 2 -- python3 -B scripts/omics_volume.py bash scripts/workflow_smoke.sh

DOCTOR_PYTHON ?= $(if $(wildcard .venv-sc/bin/python),.venv-sc/bin/python,$(PYTHON))
.PHONY: doctor
doctor:
	$(GUARD) run --label omicsflow-doctor --wait 5400 --need-gb 5 -- python3 -B scripts/omics_volume.py $(DOCTOR_PYTHON) scripts/doctor.py
