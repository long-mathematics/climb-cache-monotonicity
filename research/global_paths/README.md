# Progress on global radial and log-radial monotonicity

Research continuation dated November 30, 2026. [Read the five-page proof note](progress.pdf) ([TeX](progress.tex)). The three-level result is now Theorem 13.2 in the [revised manuscript](../../paper/climb_cache_monotonicity.pdf). The proof note is retained at its original date. [Hexagon version history](../../SUBMISSION.md)

## Proved by exact computation and analytic reduction

For **every catalogue size**, every positive CLIMB strength vector with **at most three distinct values**, and **capacities 1 through 9**, every proper log-gap derivative is strictly positive away from uniformity. Consequently the entire radial and log-radial paths are strictly increasing. Multiplicities are arbitrary positive integers; there is no lower bound tied to capacity.

Version 1 proved the all-vector case through capacity four. The revised manuscript proves the all-vector case through five and uses this three-level calculation for capacities six through nine. The unrestricted all-vector, arbitrary-capacity questions remain open.

The proof uses:

1. A labelled-row recurrence for three strength groups, treating their multiplicities as symbolic variables.
2. Exact expansion of the upper-group derivative numerator in strength gaps and **falling factorials of the multiplicities**. Falling factorials are nonnegative at every nonnegative integer multiplicity, including values below their order.
3. Complete sign checks: **6,082,362 nonzero coefficients, zero negatives** across the nine capacities. All coefficients are computed exactly using FLINT; their SHA-256 hashes are integrity records.
4. The prior floor theorem for the other group boundary, symmetry for cuts inside tied groups, and the uniform quadratic expansion for strictness.

This avoids extrapolation from finitely many catalogue sizes. It remains a computer-assisted result with trusted arithmetic/code, not a formalization or a report of additional human review.

## Independent checks and other evidence

- `verify_three_level.py`: a separate individual-item / occupied-row-subset recurrence agrees at **35 exact points** through capacity 9. It checks evaluations of both the ordinary polynomial and the falling-factorial expansion, including small multiplicities. It also checks **36 uniform linear coefficients** and **23 exact Stirling polynomial identities**.
- `certify_rays.py`: **72 complete selected rays**, with capacities through **32**, catalogue sizes through **192**, and **41,451 positive nonzero univariate coefficients**. These cover whole parameter intervals, not all vectors at those capacities.
- `search_directions.py`: no negative derivative in **3,920 floating-point profiles**, capacities 5–12 and catalogues through 48; 15 small direct-enumeration comparisons. This search is discovery evidence only.
- The note gives an exact three-item failure of the insertion-grid FKG condition. That criterion cannot be applied directly to CLIMB; this is not a counterexample to monotonicity or positive association itself.

## Reproduce

From the repository root, using Python with `python-flint==0.9.0`:

```sh
python research/global_paths/certify_three_level.py
python research/global_paths/verify_three_level.py
python research/global_paths/certify_rays.py
latexmk -norc -pdf -no-shell-escape -cd research/global_paths/progress.tex
```

The largest three-level certificate uses several GB of memory. The exact checks took minutes on the audit machine. The verifier hashes nonzero coefficients in descending lexicographic exponent order as `comma-separated exponents:integer coefficient` followed by a newline. The variable order in the primary script is $`x,s,n_0,n_1,n_2`$, where $`s`$ denotes the second gap called $`y`$ in the note. The last three exponents index falling-factorial orders.

The optional numerical search additionally needs NumPy:

```sh
python research/global_paths/search_directions.py --seconds 360 --out research/global_paths/results/numerical_search.json
```

Primary records are in `results/three_level_certificates.json`; independent checks, selected-ray certificates and the numerical search have separate files. The experimental routines for radial and fixed-ratio log-radial expansions retained in the primary module are not needed for the main three-level theorem.

## Next proof target

Prove nonnegativity of the grouped falling-factorial coefficient expansion for **every capacity**, using the recurrence in the note. That would settle the three-level class at arbitrary capacity. Extending the grouped construction to more distinct levels is a separate step. Near-uniform and eventual positivity help localize a possible log-radial counterexample, but do not control an intermediate negative interval on their own.

OpenAI Codex developed this continuation under the author's direction. The consolidated paper carries the Hexagon version history for this result.
