CLIMB: temperature-sensitive reciprocal columns
Source package accompanying the research note dated 11 October 2026

STATUS

The universal power-mean comparison (TC), universal minimum-tag entropy
covariance sign, and all-tag half-unit thermal theorem remain unproved.
The main note distinguishes proved statements from conjectures, exact
obstructions, and numerical evidence. Numerical searches are not proofs.

LAYOUT

temperature_reciprocal_work/
  temperature_reciprocal_note.tex     Main self-contained LaTeX note.
  Other .tex files                    Companion derivations and audits.
  .py, .cpp, .json                    Reproduction scripts, kernel source,
                                     exact certificates, and search records.
entropy_min_work/
  group_entropy.py/.cpp               Group-count finite-sum kernel.
  gap_dp.py/.cpp                      General-rank gap derivative kernel.
  high_precision_group.py             Independent arbitrary-precision module.
thermal_half_unit_work/
  thermal_dp.py/.cpp                  Independent full subset-DP kernel.
build_kernels.py                      Portable C++ build driver.

No compiled kernels, PDFs, logs, or caches are part of this source bundle.
The separately supplied PDF is the convenient reading copy of the note.

REQUIREMENTS

Use Python 3.10 or newer. Install the Python dependencies if necessary:

  python -m pip install numpy scipy mpmath

Exact Fraction/integer checks need only the Python standard library.
The arbitrary-precision and interval checks use mpmath. The optional
dynamic programs/searches need NumPy; optimization and a few direct
enumeration diagnostics use SciPy. Building the kernels requires a
C++17 compiler such as g++ on Linux. No network data is needed by the
mathematical checks.

Run the following commands from this package's root directory. All
script-local source and data paths are derived from __file__.

QUICK EXACT AND INDEPENDENT CHECKS

  python temperature_reciprocal_work/verify_note_fractions.py
  python temperature_reciprocal_work/search_exact_coefficients.py
  python temperature_reciprocal_work/power_mean_boundary_check.py
  python temperature_reciprocal_work/search_verify_common_shift.py
  python temperature_reciprocal_work/search_verify_sensitive.py
  python temperature_reciprocal_work/search_mean_anchor.py

These perform, respectively:

1. Exact rational verification of the main note's local reciprocal
   counterexamples, C4 capped-mean table, and fixed-background bounds.
2. 560 exact Fraction/permutation-moment checks of the temperature
   coefficients, plus integer/rational obstruction certificates.
3. Exact conditional variance/zero-power derivative checks and independent
   100-digit centered finite differences for the zero-power theorem.
4. Direct integer-weight enumeration with 80-digit outward intervals for
   the C5 common-shift one-crossing obstruction.
5. Independent 160-digit recomputation of the most sensitive retained
   ordinary, escort-weighted, and finite-comparison search candidates.
   This uses the supplied search_icv.json; no new search is launched.
6. An exact C4 Schur-convexity counterexample, followed by a small
   240-profile direct-enumeration diagnostic for the geometric-mean anchor.
   The latter diagnostic is numerical evidence only.

The scripts write their JSON results next to themselves. To preserve the
supplied records byte-for-byte, run checks in a copy of this source bundle.
The support module entropy_min_work/high_precision_group.py is imported
by check 5; its legacy standalone entry point concerns an earlier data
set and is not used by this package's reproduction commands.

OPTIONAL KERNEL BUILD

  python build_kernels.py

To choose another compatible compiler:

  python build_kernels.py --compiler clang++

The build generates four .so files next to the matching Python wrappers.
The subunit-Renyi search also regenerates its private kernel from the
supplied group kernel and invokes g++ itself when run.

OPTIONAL BROADER DIAGNOSTICS

  python temperature_reciprocal_work/search_icv.py
  python temperature_reciprocal_work/search_common_shift.py
  python temperature_reciprocal_work/search_gap_sensitive.py
  python temperature_reciprocal_work/renyi_subunit_search.py

search_icv.py reproduces the seeded 7,000-profile grouped scan: capacities
4 through 140; 261,656 capped-rank comparisons per family; original-q
entropy covariance, escort-weighted entropy covariance, and finite full
temperature versus escort comparisons. search_sensitive_metadata.json
records its ranges. Re-run search_verify_sensitive.py afterward to audit
the retained extreme floating-point candidates at high precision.

search_common_shift.py checks 1,501 minimum-zero grouped profiles and
escort powers for positivity of common-shift coefficient prefix sums
and the associated Bernstein coefficients. The known multivalley
profile is included. It does not assert universal positivity.

search_gap_sensitive.py runs differential evolution over 23 configurations
with 3 through 12 competitors, opening one rank gap by an amount in
[0,1]. The retained run used 83,108 finite-sum DP evaluations. This can
take materially longer than the exact checks.

renyi_subunit_search.py is a separate seeded 30,000-profile diagnostic
for conditional Renyi entropies of orders below one under the original
tag marginal. Its results are supplementary and do not prove (TC).

MATHEMATICAL SOURCE BUILD

With a standard LaTeX distribution containing the packages named in the
main note's preamble, run:

  cd temperature_reciprocal_work
  latexmk -pdf -interaction=nonstopmode -halt-on-error temperature_reciprocal_note.tex

The main note has an inline bibliography and does not need BibTeX or
external figures. Some companion .tex files are standalone notes; others
are section fragments intended to be read as source or included in an
article, and therefore are not separate compilation targets.
