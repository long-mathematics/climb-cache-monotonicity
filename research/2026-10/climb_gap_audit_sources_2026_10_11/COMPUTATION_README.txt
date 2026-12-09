CLIMB gap-polynomial audit sources
================================

Python 3.9 or later, standard library only. No compiler, package install,
network access, repository checkout, or absolute workspace path is needed.
Commands may be run from this directory, or prefix each script with its
directory path. Result files are written beside the scripts.

Quick exact checks:

    python exact_obstruction_verifier.py
    python audit_accounting.py

The first independently verifies the noise-minor obstruction, its finite
M=2,...,12 coefficient checks, a concrete numerical ratio reversal, and the
N=3 rectangle-covariance obstruction. The algebraic infinite-family proof
is given in audit_summary.txt. The second reads the saved JSON, checks
duplicate coefficient hashes, and regenerates exact case accounting.

Reproduce finite core/Q computations:

    python gap_polynomial_audit.py --small
    python gap_polynomial_audit.py --large-gap
    python stress_gap_exponents.py

These regenerate small_case_results.json, large_gap_results.json, and
stress_gap_results.json. Their union has 384 distinct polynomials, not
54+139+221 distinct cases. See audit_accounting.json for overlap details.
These are finite coefficient checks, not a proof for arbitrary N or b.

Optional noise scans:

    python noise_minor_audit.py
    python noise_localization.py

The first scans our explicitly defined adjacent coefficient minors and
stops at the first negative system/minor; it does not reproduce an
unavailable Claude implementation. The second checks only the nearby
family N=5,b=(1,M,M),rho=1,M=2,...,8, stopping each system at its first
negative minor. Every negative coefficient is checked independently.
Some scans can take longer than the small exact verifiers. Recorded times
are machine-dependent and are not mathematical certificates.

Files:
- gap_polynomial_audit.py: primary sparse integer polynomial engine.
- stress_gap_exponents.py: explicit selected unequal-exponent cases.
- noise_minor_audit.py: our precise adjacent-noise-minor test.
- noise_localization.py: short family localization.
- exact_obstruction_verifier.py: standalone exact obstruction verifiers.
- audit_accounting.py: per-file counts, overlaps, and hash consistency.
- *_results.json: per-case exact summaries, witnesses, and hashes.
- audit_accounting.json: deduplicated counts and overlaps.
- audit_summary.txt: definitions, findings, exact counterexample proofs.
- claude_notes.txt: supplied claims; provenance is separate from this audit.

The injection engine assumes strictly positive slot exponents. Zero
exponents used as unselected item coordinates are allowed internally.
Extending to zero slot exponents needs additional combinatorial factors;
do not silently pass zero slots to the current engine.
