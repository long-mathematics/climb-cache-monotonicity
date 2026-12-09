CLIMB minimum-tag conditional-entropy covariance
Research results, 11 October 2026

Read entropy_min_note.pdf first. The universal all-temperature E_min
inequality is not proved in this package.

Proved, with full arguments in the main note:

1. For every fixed nonconstant minimum-tag competitor profile and every
   capacity, the Shannon covariance is strictly negative for sufficiently
   small positive inverse temperature. Its exact cubic coefficient is
   given in Section 4.
2. Every positive equal-competitor profile has a neighborhood satisfying
   E_min, with equality for equal competitors.
3. Every fixed nonconstant minimum-tag ray has negative covariance at
   sufficiently large inverse temperature. A unique minimum has the
   explicit Lambert-W sufficient bound in Section 6. Tied minima have
   the stated negative leading asymptotic.
4. E_min holds at every temperature in every capacity for a tag at zero
   with competitors (u,...,u,u+d), u>=0, d>0.
5. Two-valued competitors have maximal conditional entropy at endpoint
   omissions. This gives E_min whenever the tag mean is at most two.
6. The cofactor-power mean comparison is certified at power two for
   capacities 3, 4, and 5 by exact integer polynomial arithmetic.

The source package also contains exact or interval-certified obstructions:
nonconsecutive ranks, Renyi entropies above order one, favorable signs
for every entropy threshold, mirrored-pair signs, and several stronger
association/majorization proposals. None is a counterexample to the
original Shannon E_min statement with consecutive ranks.

Organization:

- entropy_min_note.pdf / .tex: self-contained main report.
- entropy_min_work/: independent proof drafts, group-count and general-rank
  dynamic programs, exact/interval checks, search scripts, and JSON data.
- thermal_half_unit_work/: the independently written full subset DP,
  reciprocal-column proof, replica certificates, and Renyi obstruction.

Requirements:

Python 3.10+; numpy, scipy, mpmath; a C++17 compiler (g++ by default).
The pure exact-integer replica certificate and Fraction obstruction
checker do not need a C++ compiler. Compiling the report needs a standard
LaTeX installation with lmodern, microtype, amsmath, mathtools, hyperref,
and fancyhdr.

Quick reproduction from the extracted package root:

  python build_kernels.py
  python entropy_min_work/verify_entropy_note.py
  python entropy_min_work/high_temperature_check.py
  python thermal_half_unit_work/replica_two_certificate.py
  python thermal_half_unit_work/collision_purity_obstruction.py
  python entropy_min_work/group_entropy.py
  python entropy_min_work/threshold_counterexample.py

The first command creates three platform-specific shared libraries.
The archive intentionally includes source rather than prebuilt libraries.
Set CXX to the path of another C++17 compiler if needed.

Some exploratory scripts use files in their own directory. Run these with
entropy_min_work as the working directory:

  python high_precision_group.py
  python low_temperature_checks.py
  python verify_pair_intervals.py

The recorded search JSON files and search_summary.txt contain the completed
searches; there is no need to rerun them to inspect the results. Broad search
or high-precision scripts can take materially longer than the quick checks.
All floating diagnostics are identified as such; exact or interval arithmetic
is explicitly marked. The near-zero false reversals were independently
reevaluated at higher precision.

To rebuild the report, run pdflatex twice on entropy_min_note.tex.

Scope for the thermal half-unit target:

E_min plus the established monotone log-concave marginal bound proves the
half-unit inequality for minimum tags. The all-profile, all-temperature
entropy sign remains open, as does the separate extension from minimum
tags to arbitrary tags. No thermal-gradient ordering is assumed.
