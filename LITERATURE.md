# Literature and citation check — November 30, 2026

This is a targeted primary-source search, including recent releases, not a guarantee of exhaustive priority. Dates below are publication/revision dates from the primary records. Search conducted on November 30 in America/New_York (the services may display December 1 UTC).

## Sources incorporated

| Source | Verified version and relevance | Treatment |
|---|---|---|
| Christian Coester, *Transposition Is Nearly Optimal for IID List Update* | [arXiv:2603.10244v2](https://arxiv.org/abs/2603.10244v2), revised November 9, 2026; Algorithm 1 and its inverse compared with the repeated-zero adaptation | Retained explicit attribution to the original injection; v1 and current v2 checked |
| Sarut Vanichpun and Armand M. Makowski, *Comparing strength of locality of reference: Popularity, majorization, and some folk theorems* | [INFOCOM 2004 primary PDF](https://www.cs.kent.edu/~javed/class-IAD06S/papers-2004/17_4.pdf), Section IX: CLIMB law, non-Schur behavior, eventual Zipf result | Retained; no novelty claim for these established facts |
| Sarut Vanichpun, *Comparing Strength of Locality of Reference: Popularity, Temporal Correlations, and Some Folk Theorems for the Miss Rates and Outputs of Caches* | [University of Maryland dissertation, 2005](https://api.drum.lib.umd.edu/server/api/core/bitstreams/43860a4a-17aa-4b4d-84c4-f17926b610f3/content), Conjecture 8.9, printed page 85 | Added explicit citation for the Zipf special case of the log-radial question |
| Christopher D. Long, *Radial Extremality for LRU Caching and the Fill--Holst Conjecture* | [arXiv:2605.26107v1](https://arxiv.org/abs/2605.26107v1), May 25, 2026; exact radial result for LRU, using exponential ages | Added; distinguished its LRU representation from the CLIMB product law |
| Clayton Mizgerd, *Transposition achieves OPT+O(1) in polynomial time for IID list update* | [arXiv:2609.28397v1](https://arxiv.org/abs/2609.28397v1), September 23, 2026; Theorem 1.2 concerns full-list finite-time performance | Added context; not used to infer finite-cache stationary or monotonicity results |
| Yirong Wang, Peter Desnoyers and Benny Van Houdt, *TTL Approximations for a Family of CLOCK-Like Cache Replacement Policies* | [arXiv:2611.24549v1](https://arxiv.org/abs/2611.24549v1), November 18, 2026; TTL approximation and empirical Schur-concavity for CLOCK-like policies | Added a limited contextual comparison; not cited as an exact CLIMB theorem |

## Recent candidates screened

- [arXiv:2611.17083v1](https://arxiv.org/abs/2611.17083v1), November 12: list update with time windows and delays without batch serving. Competitive delayed-service model, not stationary IID CLIMB.
- [arXiv:2611.13750v1](https://arxiv.org/abs/2611.13750v1), November 10: per-page maximum delay, batching and competitive analysis. Different cost and request model.
- [arXiv:2610.21035v1](https://arxiv.org/abs/2610.21035v1), October 15: size-aware cache policies and SIEVE approximations. Does not address the product-form monotonicity claims.
- [arXiv:2610.16045](https://arxiv.org/abs/2610.16045): stochastic weighted caching with per-request predictions. Different information model and comparator.
- [arXiv:2610.40824v1](https://arxiv.org/abs/2610.40824v1): lower bounds for distributional paging under Markov and independent inter-arrival models. Its factors two and four concern other policies and source models, not CLIMB's same-capacity static comparison.
- Other recent cache-related records were predominantly hardware, KV-cache/LLM, delayed paging or unrelated uses of transposition. Those topics are not evidence for or against the present inequalities.

## Search coverage and limits

The arXiv Atom API was queried, sorted by last update, with:

1. `(all:CLIMB AND (all:cache OR all:caching)) OR ti:"list update" OR (all:caching AND all:monotonicity)` — 99 returned records, all titles screened; relevant abstracts and primary texts inspected.
2. `(all:cache OR all:caching OR all:"list update" OR all:transposition) AND (cat:cs.DS OR cat:cs.PF OR cat:math.PR OR cat:math.CO) AND submittedDate:[202610010000 TO 202612012359]` — 89 records, all returned; targeted abstracts screened.
3. A broad October–November cache/self-organizing search and a 2026 keyword search were used as supplementary discovery. These broad searches were capped at 200 results and are not claimed complete.

Hexagon's own Atom API was queried across all available dates with `all:cache OR all:caching OR all:"list update" OR all:"locality of reference" OR all:"log-gap" OR all:"log-radial"`. Its sole hit was an unrelated number-field paper mentioning a computational cache. The JSON works search for `CLIMB` returned zero works. Searches of the public web index provided a secondary check. No directly relevant Hexagon work was located; title/abstract search cannot rule out unindexed or unmentioned results inside PDFs.

The account submission list was separately inspected before depositing: eight existing submissions, none for this paper. That account check is separate from the literature search.

## Conclusion

No located recent source proves or disproves the unrestricted CLIMB radial or log-radial conjecture, or supersedes the floor-path proof. The bibliography was expanded from two to six references. All claims of scope remain explicit: global log-gap/radial/log-radial results at capacities at most four, two-level paths at every capacity, a local theorem near uniformity for arbitrary positive exponents, and eventual log-radial monotonicity for every fixed nonuniform vector. The remaining intermediate log-radial range and global radial question stay open in this work.
