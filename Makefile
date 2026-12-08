PYTHON ?= python3

.PHONY: check pdf extended-check clean

check:
	$(PYTHON) scripts/certify.py --max-capacity 4 --output results/certificates.json > results/certification.log
	$(PYTHON) scripts/verify_injection.py > results/injection.log
	$(PYTHON) scripts/check_exact.py > results/exact_checks.json
	$(PYTHON) scripts/check_structural.py > results/structural_checks.json
	$(PYTHON) scripts/check_extensions.py > results/extension_checks.json
	$(PYTHON) scripts/check_slice_avoidance.py

pdf:
	cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error climb_cache_monotonicity.tex

extended-check:
	$(PYTHON) scripts/check_whole.py > results/whole_gap_recheck.log

clean:
	cd paper && latexmk -c climb_cache_monotonicity.tex

.PHONY: capacity6-check
capacity6-check:
	$(PYTHON) research/capacity6/test_audit.py
	$(PYTHON) research/capacity6/audit.py --probes
