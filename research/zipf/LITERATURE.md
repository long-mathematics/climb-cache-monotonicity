# Zipf conjecture: attribution and published status

Original search November 30, 2026. Scope updated December 7. This is a targeted search, not an exhaustive citation or priority audit.

## Exact original statement

Sarut Vanichpun, *Comparing Strength of Locality of Reference: Popularity, Temporal Correlations, and Some Folk Theorems for the Miss Rates and Outputs of Caches*, University of Maryland dissertation, 2005: [primary PDF, printed page 85 / PDF page 98](https://api.drum.lib.umd.edu/server/api/core/bitstreams/43860a4a-17aa-4b4d-84c4-f17926b610f3/content#page=98).

Conjecture 8.9 concerns strict decrease of the **CLIMB miss rate as the Zipf exponent increases**, for arbitrary catalogue size and cache capacity (with empty/full caches excluded for strictness). It is not a conjecture about output-popularity majorization, nor about CLIMB being optimal among cache policies.

The preceding Theorem 8.8 on printed pages 84–85 states that there exist a sufficiently large exponent and a fixed positive separation such that the miss rate decreases when the two exponents exceed those thresholds. Equation (8.32) gives the miss-rate equivalent $`2(C+1)^{-\alpha}`$. An asymptotic equivalent alone cannot establish a local derivative sign. The submitted manuscript's differentiated eventual result is stronger in this respect.

The earlier Vanichpun–Makowski INFOCOM 2004 paper, [primary PDF](https://www.cs.kent.edu/~javed/class-IAD06S/papers-2004/17_4.pdf), Section IX, provides the CLIMB product law and relevant large-exponent background.

## Search and interpretation

Queries included exact combinations of `Vanichpun`, `Conjecture 8.9`, `CLIMB`, `Zipf`, `monotonicity`, `strictly decreasing`, and `proof`, including arXiv-restricted searches and recent-year terms. The earlier repository-wide [literature record](../../LITERATURE.md) also records the arXiv and Hexagon check conducted before submission.

No published resolution of the full Conjecture 8.9 was found. The defensible description is **apparently still open as of this search**. Search absence is not proof that no resolution exists.

Related search hits do not settle it:

- Counterexamples to output-cache majorization address another conjecture (the dissertation discusses these separately, in Sections 8.2 and 8.4).
- Gast and Van Houdt's work on exact cache-list models and counterexamples to CLIMB optimality addresses policy comparison, not the exponent derivative for a fixed policy: [2015 primary paper](https://win.uantwerpen.be/~vanhoudt/papers/2015/sigmetrics2015.pdf).
- Results for LRU use a different stationary representation. The repository's [earlier literature record](../../LITERATURE.md) separately identifies the 2026 LRU radial result.
- Karp, Vishnyakova and Zhang, [*Unimodality preservation by ratios of functional series and integral transforms*, arXiv:2408.01755](https://arxiv.org/abs/2408.01755), last revised March 1, 2025, concerns general ratio-preservation methods. Its abstract does not resolve this CLIMB problem. The Abel-prefix implication in these notes is proved directly; no unverified theorem from that paper is used.

## What the new research does establish

The [earlier proof note](progress.pdf) proves the all-exponent Zipf case for every capacity when $`N \le 10`$, by a rigorous finite certificate, and a separate large-catalogue theorem for arbitrary fixed capacity and noncritical exponents below one. The [new transport note](transport.pdf) proves cumulative positivity for arbitrary catalogue size through capacity five, and a stronger general log-gap result at those capacities. The [revised manuscript](../../paper/climb_cache_monotonicity.pdf) extends the large-catalogue theorem to each fixed $`0\lt \alpha\le1`$, including the reciprocal transitions. The full 2005 conjecture remains open.

The [December 7 note](../capacity6/RESEARCH_NOTE.pdf) extends log-gap monotonicity through capacity six. The occupancy argument uses the permanent construction in [Choe, Oxley, Sokal and Wagner, Theorem 10.2](https://arxiv.org/pdf/math/0202034#page=64) and conditional negative association in [Borcea, Brändén and Liggett, Theorem 4.9](https://arxiv.org/pdf/0707.2340#page=24). These results concern occupied sets. The required multilevel energy inequality for permutations remains unproved.

## LRU versus CLIMB, and further related searches

The original thesis states the LRU conjecture as **Conjecture 8.2**, printed page 71 / [PDF page 84](https://api.drum.lib.umd.edu/server/api/core/bitstreams/43860a4a-17aa-4b4d-84c4-f17926b610f3/content#page=84). Conjecture 8.9 is the separate CLIMB assertion. The December LRU paper now reports a proof for normalized power families and the finite-catalogue LRU Zipf conjecture. Its pair identity depends on the LRU occupancy law. In the three-item CLIMB example the two candidate kernel entries differ. [Published LRU version](https://hexagonmath.org/abs/2612.00064v1) · [CLIMB computation](transport.pdf)

Additional primary-source searches considered:

- Colin McSwiggen and Siddhartha Sahi, [*Majorization Inequalities from Logarithmic Convexity*, arXiv:2605.12680v3](https://arxiv.org/abs/2605.12680v3), revised September 24, 2026. Its majorization results concern symmetric-function families; no theorem from it is used to infer the CLIMB cumulative condition.
- Suvrit Sra, [*Monotonicity of Turán-ratios of symmetric polynomials*, v1](https://suvrit.github.io/papers/sym-turan/), October 7, 2026, [Hexagon 2610.00720v1](https://hexagonmath.org/2610.00720v1). It treats Schur-polynomial ratios at two-level arguments. It is related background, not a resolution of the CLIMB product-threshold question, and no result from it is used in the transport proof.
