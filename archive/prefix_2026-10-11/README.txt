CLIMB: prefix monotonicity and a sharp miss bound
11 October 2026

Start with climb_prefix_and_miss_bound_note.pdf (or its LaTeX source).

PROVED IN THIS PASS
1. Coester's word injection extends to the CLIMB staircase with repeated
   zero levels. The inverse excludes untouched zero words.
2. The standard CLIMB/static miss ratio is at most 2 for every N>C>=1;
   this constant is sharp for every fixed pair (N,C).
3. For cache weights product_i p_i^(beta*level_i), while the request
   probabilities p remain fixed, the ratio is <=1+1/beta for beta>=1.
   This is a family of bounds and does not prove temperature monotonicity.
4. At C=2, every proper prefix logarithmic tilt strictly increases the
   hit probability at every positive nonconstant ordered profile, for
   every catalogue size N>=3. The proof is analytic.
5. All nine reported finite prefix gap certificates were independently
   reproduced, including N=6,C=4.

STILL OPEN
The universal minimum-tag conditional-entropy covariance sign E_min;
the universal half-unit thermal inequality; the general mixed-gap
prefix derivative theorem. The new miss bound does not imply them.
Existing all-tag thermal certificates through C=5 are unchanged.

ATTRIBUTION
The word injection is Christian Coester's Algorithm 1, arXiv:2603.10244v1.
The repeated-zero extension and finite-cache consequences are derived
here. A comprehensive novelty determination has not been completed.
The supplied paper itself is not redistributed in this source package.

VERIFICATION
Run commands from this directory. No preceding research folder is needed.

python3 coester_truncated_injection_check.py
    Enumerates 212400 negative objects and checks admissibility,
    output deficits, the explicit inverse, and absence of collisions.

python3 coester_extension_independent_audit.py
    Independent direct-state exact per-item and miss-bound polynomials;
    does not use the injection implementation.

python3 c2_prefix_check.py
    Symbolic identities and 496 exact profiles/2693 proper prefixes.
    This checker requires SymPy.

python3 prefix_families_check.py
    Exact direct-state checks for equal-exponent and two-level families.

python3 exact_prefix_verifier.py
python3 prefix_audit_accounting.py
python3 prefix_gap_audit.py --mode claimed
    Independent exact reproduction of all nine claimed staircase systems.

python3 prefix_gap_audit.py --mode small
python3 prefix_gap_audit.py --mode stress
    Additional finite checks. Across all scans, removing overlaps:
    89 systems;257 prefix polynomials;4121157 nonzero coefficients;
    zero negative coefficients. These are finite certificates only.

python3 numerical_prefix_ratio.py
    Optional floating-point diagnostic; requires NumPy. Observations
    are not substituted for any universal proof.

All exact polynomial/injection checks use Python's standard library.
The symbolic component of c2_prefix_check.py additionally uses SymPy.
No dependency installation is performed by these scripts.

WRITTEN PROOFS
coester_truncated_extension.tex: full forward map/inverse and consequences.
c2_prefix_proof.tex: complete all-N analytic prefix proof at capacity two.
prefix_bridges_and_families.tex: derivative split, radial implications,
  equal-exponent and two-popularity-level prefix identities.
coester_extension_independent_review.txt: independent written proof audit.

The .json files record exact check scopes and results. HASHES.json records
SHA-256 hashes of the supplied files except itself.
