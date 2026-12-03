# CLIMB cache monotonicity

Christopher D. Long · Hexagon **2612.00041v2**, submitted December 3, 2026

[Read the manuscript](paper/climb_cache_monotonicity.pdf) · [LaTeX source](paper/climb_cache_monotonicity.tex) · [Hexagon version history](SUBMISSION.md) · [Claim ledger](AUDIT.md)

For a cache of capacity $`C`$ and a catalogue of size $`N`$, increasing a log gap means multiplying the strengths of the most popular $`k`$ items by a common factor while holding the others fixed. The paper asks when this increases the stationary hit probability.

| Strengths or path | Proved range |
| --- | --- |
| Arbitrary positive strengths, standard CLIMB | Strict increase in every proper log gap away from uniformity for $`1\le C\le5`$ and every $`N\gt C`$. Radial and log-radial monotonicity follow. All primitive polynomials have nonnegative additive-gap coefficients in this range. |
| At most three distinct strengths | Every catalogue size and multiplicity through capacity nine. Two strength levels are covered at every nonempty, nonfull capacity. |
| Zipf strengths $`p_i=i^{-\alpha}`$ | Positive hit-rate derivative for every $`\alpha\gt 0`$ at every capacity when $`N\le10`$, and for every catalogue size through capacity five. |
| Large Zipf catalogues | For every fixed $`C`$ and fixed $`0\lt \alpha\le1`$, the derivative is positive for sufficiently large $`N`$. The proof is pointwise at reciprocal transitions. It is uniform on compact intervals below one that avoid those transitions. |
| Positive real row and request exponents | Strict monotonicity along coalescing lower-floor paths, near-uniform log-gap positivity with a catalogue-size-independent neighborhood, and eventual strict increase on each fixed nonconstant log-radial path. |

The standard CLIMB miss rate is at most twice the optimal static miss rate at the same capacity. This factor is sharp, and the paper gives an explicit positive deficit for each positive vector. Tempering the cache law by $`\beta\ge1`$ with the requests fixed gives the bound $`1+1/\beta`$. At every capacity the paper also proves maximal-support positivity and identifies the first two non-baseline gap layers.

**Open questions.** For arbitrary strengths at capacity six and above, the general derivative sign remains open. At capacity six a closed-set witness excludes one specific transport proof. Vanichpun’s full Zipf Conjecture 8.9 also remains open, including finite catalogue sizes beyond the proved ranges. [Literature and attribution](research/zipf/LITERATURE.md)

## Proofs and reproducibility

- The 42 integer-flow certificates contain 95,020 positive transfers. Together with symmetry and a maximal-support identity they cover 105 primitive kernels. [Transport proof and verification commands](research/zipf/README.md)
- A grouped recurrence checks 6,082,362 coefficients with the three multiplicities kept symbolic. [Three-level proof and verifier](research/global_paths/README.md)
- Conditioning on nested eligible sets gives an exact formula for the probability that a set of labels is absent. It implies pairwise nonpositive occupancy covariances conditional on those sets. The same calculation supplies a conditional hit probability. [Clock and slice matching](research/clock_augmentation.md)
- The earlier proof notes and their PDFs document the development of the revised paper. The [Hexagon record](SUBMISSION.md) identifies the deposited work and its source versions.

## Run the checks

Use Python 3.10 or newer, `python-flint==0.9.0`, and (for the PDF) a TeX installation with `latexmk`.

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
make check PYTHON=.venv/bin/python
make pdf
```

`make check` regenerates the 60 primitive certificates, verifies the word injection and inverse exhaustively on the listed finite domains, performs rational floor/odds/miss checks, and verifies structural and conditional-avoidance identities. It writes machine-readable records to `results/`. The complete check uses exact integers or rational numbers; floating-point sampling is not a premise of a theorem.

Selected verification totals follow.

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

The primary generator uses overlap matchings and exponent-orbit multiplicities. An independent reference implementation constructs $`F=ZP`$, $`G`$, and the derivative polynomial directly, without the hit-numerator cancellation. Full polynomial equality is checked for all supports through capacity 3 and for capacity 4 at supports 5 and 6.

Coefficient hashes serialize nonzero terms in descending lexicographic exponent order, as comma-separated exponents, a colon, the integer coefficient, and a newline. SHA-256 records identify the checked polynomial; the verifier actually checks every coefficient's sign.

```sh
# Optional historical whole-catalogue check, considerably slower:
make extended-check PYTHON=.venv/bin/python
```

The literature record includes the November search and the December assessment of Adam Guetz and Google DeepMind. [Primary sources and research impact](LITERATURE.md)

## Attribution and scope

CLIMB's stationary law and its failure of ordinary majorization monotonicity are established background; see Vanichpun and Makowski, *Comparing strength of locality of reference*, INFOCOM 2004. The per-item comparison uses the sign-eliminating word injection of [Christian Coester, arXiv:2603.10244](https://arxiv.org/abs/2603.10244). The adaptation here singles out one active zero-length word and excludes untouched zeros when constructing the inverse. No claim is made to originate Coester's injection or his full-list comparison.

The archive contains recovered earlier research drafts and code. Those files are preserved unchanged and may contain superseded terminology or broader historical claims. The consolidated manuscript and `AUDIT.md` govern this release. Mathematical audit and exact replay do not constitute an exhaustive priority search or external peer review.

No private chat exports, local environment, browser downloads, or credentials are included in this repository.
