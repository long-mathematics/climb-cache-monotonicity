# CLIMB cache monotonicity

Research manuscript and exact verification code by Christopher D. Long, revised November 30, 2026.

[Read the manuscript](paper/climb_cache_monotonicity.pdf) · [LaTeX source](paper/climb_cache_monotonicity.tex) · [Claim ledger and proof audit](AUDIT.md) · [Source provenance](PROVENANCE.md)

Submitted to Hexagon as **2612.00041v1** on November 30, 2026 (America/New_York), under **CC BY 4.0**. See the [submission record](SUBMISSION.md) for the exact source revision, receipt and publication-status link.

The manuscript establishes:

- **Every capacity:** strict monotonicity along coalescing lower-floor paths for product-form injective placements, with arbitrary positive real row and request exponents. Empty/full caches are degenerate constant cases.
- **Standard CLIMB:** a sharp miss-probability ratio of at most **2** against the optimal static cache of the same capacity. This extends Christian Coester's word injection to repeated zero lengths; the injection is credited to Coester.
- **Tempered cache laws:** ratio at most **1 + 1/β**, for β ≥ 1, with request weights held fixed. This bound does not prove temperature monotonicity.
- **Every catalogue size, capacities 1–4:** strict log-gap monotonicity, hence radial and log-radial monotonicity, via support lifting and 60 exact polynomial certificates.
- **Every capacity:** positive maximal-support primitive kernels and positive first and second non-baseline gap-degree layers.
- **Arbitrary positive real row/request exponents:** strict log-gap monotonicity near uniformity, with a neighborhood independent of catalogue size, and an exact quadratic response formula.
- **Arbitrary positive real row/request exponents:** eventual strict log-radial monotonicity for every fixed nonuniform vector, including tied maxima.
- **Standard CLIMB:** an explicit positive deficit below the factor-two bound for every positive strength vector.

The unrestricted global log-gap, radial and log-radial conjectures remain open. The local and eventual results leave an intermediate log-radial range uncontrolled. The submitted manuscript establishes the unrestricted catalogue-size result through capacity four; the post-submission capacity-five extension is described below. A false individual-exponent-shape strengthening and an exact majorization counterexample are documented.

## Clock augmentation research handoff

[Conditioned Poisson clocks and auxiliary-threshold sampling](research/clock_augmentation.md) gives exact representations of the CLIMB stationary law, proof details, finite verification and a scoped continuation task. It connects the Luce/Tsetlin clock investigation to this program while retaining the unresolved all-capacity monotonicity questions.

## Continuing research

Post-submission developments are collected in [the global-monotonicity research notes](research/global_paths/README.md), including a [proof note](research/global_paths/progress.pdf), exact verification scripts and machine-readable results. The current notes establish the three-level case through capacity nine, with arbitrary catalogue size and multiplicities, and record the remaining arbitrary-capacity questions.

The submitted manuscript in `paper/` remains fixed at Hexagon **2612.00041v1**. Continuing work belongs in `research/` until significant results warrant a manuscript revision or a follow-up paper. Research-note results are not part of the submitted version.

[The Zipf research notes](research/zipf/README.md) add a rigorous Dirichlet-prefix certificate for **every exponent and every capacity when N ≤ 10**, and a separate theorem for **arbitrary fixed capacity and sufficiently large catalogues**, uniformly on compact subsets of `0 < α < 1` away from reciprocal transition exponents. They include a [proof note](research/zipf/progress.pdf), independent verification and a [status check of Vanichpun's Conjecture 8.9](research/zipf/LITERATURE.md). The full Zipf conjecture remains unresolved by this work.

The latest [transport proof](research/zipf/transport.pdf) establishes **Zipf cumulative-coefficient positivity for every catalogue size through capacity five**. Its stronger identities also extend **general log-gap, radial and log-radial monotonicity to capacity five**, without restricting the strengths. There are 42 published integer-flow certificates and 95,020 independently verified transfers. An exact capacity-six obstruction disproves this restricted transfer method, not the Zipf conjecture. The note also distinguishes the concurrent LRU power-family argument from CLIMB and checks an explicit obstruction to transferring its symmetric occupancy identity.

## Reproduce

Use Python 3.10 or newer, `python-flint==0.9.0`, and (for the PDF) a TeX installation with `latexmk`.

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
make check PYTHON=.venv/bin/python
make pdf
```

`make check` regenerates the 60 primitive certificates, verifies the word injection and inverse exhaustively on the listed finite domains, performs rational floor/odds/miss checks, and verifies structural identities. It writes machine-readable records to `results/`. The complete check uses exact integers or rational numbers; floating-point sampling is not a premise of a theorem.

Fresh verification totals:

| Check | Result |
|---|---:|
| Required primitive kernels through capacity 4 | 60 |
| Nonzero gap coefficients checked | 2,711,745 |
| Negative coefficients | 0 |
| Word-map inputs, exact inverse and collision checks | 212,401 |
| First / second layer coefficients | 310 / 1,048 |
| Maximal-support polynomial identities | 20 |
| Larger-catalogue support-lifting evaluations | 6 |
| Exact floor/odds-recursion instances | 150 |
| Exact miss comparisons at β = 1, 2, 3 | 180 |
| Generalized first gap derivatives / maximal-support identities | 240 / 12 |
| Uniform covariances / quadratic directional coefficients | 350 / 45 |
| Strict-miss remainder polynomials | 15 |
| Rational-exponent near-uniform derivatives | 55 |
| Eventual log-radial asymptotic identities | 110 |
| Additional whole derivatives for every N ≤ 7 | 91 |
| Nonzero coefficients in additional whole checks | 83,951,246 |

The primary generator uses overlap matchings and exponent-orbit multiplicities. An independent reference implementation constructs `F = Z P`, `G`, and the derivative polynomial directly, without the hit-numerator cancellation. Full polynomial equality is checked for all supports through capacity 3 and for capacity 4 at supports 5 and 6.

Coefficient hashes serialize nonzero terms in descending lexicographic exponent order, as comma-separated exponents, a colon, the integer coefficient, and a newline. SHA-256 records identify the checked polynomial; the verifier actually checks every coefficient's sign.

```sh
# Optional historical whole-catalogue check, considerably slower:
make extended-check PYTHON=.venv/bin/python
```

See [the literature check](LITERATURE.md) for the November 30 arXiv and Hexagon search and the expanded bibliography.

## Attribution and scope

CLIMB's stationary law and its failure of ordinary majorization monotonicity are established background; see Vanichpun and Makowski, *Comparing strength of locality of reference*, INFOCOM 2004. The per-item comparison uses the sign-eliminating word injection of [Christian Coester, arXiv:2603.10244](https://arxiv.org/abs/2603.10244). The adaptation here singles out one active zero-length word and excludes untouched zeros when constructing the inverse. No claim is made to originate Coester's injection or his full-list comparison.

The archive contains recovered earlier research drafts and code. Those files are preserved unchanged and may contain superseded terminology or broader historical claims. The consolidated manuscript and `AUDIT.md` govern this release. Mathematical audit and exact replay do not constitute an exhaustive priority search or external peer review.

No private chat exports, local environment, browser downloads, or credentials are included in this repository.
