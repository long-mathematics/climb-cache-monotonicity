# CLIMB cache monotonicity

Christopher D. Long · Research updated December 7, 2026

**CLIMB hit probability increases strictly with every proper log gap through capacity six** for every nonuniform positive catalogue with more items than cache slots. For Zipf requests this gives a positive derivative at every positive exponent. The general problem remains open.

[Capacity-six proof (PDF)](research/capacity6/RESEARCH_NOTE.pdf) · [Source](research/capacity6/RESEARCH_NOTE.tex) · [Audit and reproduction](research/capacity6/) · [Original certificates](research/capacity6/CLIMB_Zipf_Certificates_2026-12-05.zip)

The December 7 research supplement extends the capacity-five theorem in Hexagon **2612.00041v2**. The submitted manuscript and its records remain unchanged.

[Read the manuscript](paper/climb_cache_monotonicity.pdf) · [LaTeX source](paper/climb_cache_monotonicity.tex) · [Hexagon version history](SUBMISSION.md) · [Claim ledger](AUDIT.md)

For a cache of capacity $`C`$ and a catalogue of size $`N`$, increasing a log gap means multiplying the strengths of the most popular $`k`$ items by a common factor while holding the others fixed. The paper asks when this increases the stationary hit probability.

| Strengths or path | Proved range |
| --- | --- |
| Arbitrary positive strengths, standard CLIMB | Strict increase in every proper log gap away from uniformity for $`1\le C\le6`$ and every $`N\gt C`$. Radial and log-radial monotonicity follow. All primitive polynomials have nonnegative additive-gap coefficients in this range. |
| At most three distinct strengths | Every catalogue size and multiplicity through capacity nine. Two strength levels are covered at every nonempty, nonfull capacity. |
| Zipf strengths $`p_i=i^{-\alpha}`$ | Positive hit-rate derivative for every $`\alpha\gt 0`$ at every capacity when $`N\le10`$, and for every catalogue size through capacity six. Sections 3–4 of the supplement give explicit small- and large-exponent bounds for every capacity. |
| Large Zipf catalogues | For every fixed $`C`$ and fixed $`0\lt \alpha\le1`$, the derivative is positive for sufficiently large $`N`$. The proof is pointwise at reciprocal transitions. It is uniform on compact intervals below one that avoid those transitions. |
| Positive real row and request exponents | Strict monotonicity along coalescing lower-floor paths, near-uniform log-gap positivity with a catalogue-size-independent neighborhood, and eventual strict increase on each fixed nonconstant log-radial path. |

The standard CLIMB miss rate is at most twice the optimal static miss rate at the same capacity. This factor is sharp, and the paper gives an explicit positive deficit for each positive vector. Tempering the cache law by $`\beta\ge1`$ with the requests fixed gives the bound $`1+1/\beta`$. At every capacity the paper also proves maximal-support positivity and identifies the first two non-baseline gap layers.

**Open questions.** The unrestricted log-gap problem and Vanichpun’s Zipf Conjecture 8.9 remain open in general from capacity seven onward. A sufficient permutation-energy inequality holds for two field levels. The multilevel case is open. The stronger cumulative-prefix certificate for arbitrary catalogues still reaches capacity five. [Literature and attribution](research/zipf/LITERATURE.md)

## Proofs and reproducibility

- **Capacity six.** Allowing balancing moves within either block overcomes the obstruction to transfers solely across the cut. All 51 finite cases pass with 2,247,785 positive transfers. The other 12 cases follow from the maximal-support identity, also checked coefficient by coefficient. [Proof and verification record](research/capacity6/README.md)
- **Capacities one through five.** The 42 integer-flow certificates contain 95,020 positive transfers. Together with symmetry and a maximal-support identity they cover 105 primitive kernels. [Transport proof and verification commands](research/zipf/README.md)
- A grouped recurrence checks 6,082,362 coefficients with the three multiplicities kept symbolic. [Three-level proof and verifier](research/global_paths/README.md)
- Conditioning on nested eligible sets gives an exact formula for the probability that a set of labels is absent. It implies pairwise nonpositive occupancy covariances conditional on those sets. The same calculation supplies a conditional hit probability. [Clock and slice matching](research/clock_augmentation.md)
- The earlier proof notes and their PDFs document the development of the revised paper. The [Hexagon record](SUBMISSION.md) identifies the deposited work and its source versions.

## Run the checks

The capacity-six proof replay uses only Python 3.10 or newer and reads the ZIP directly. Run `make capacity6-check` for all witnesses, exact placement comparisons, the maximal-support identity and corruption tests. [Machine-readable report](research/capacity6/verification.json)

For the earlier checks use Python 3.10 or newer, `python-flint==0.9.0`, and (for the PDF) a TeX installation with `latexmk`.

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

The archive contains recovered earlier research drafts and code. Those files are preserved unchanged and may contain superseded terminology or broader historical claims. The consolidated manuscript, December 7 supplement and [claim ledger](AUDIT.md) describe the current results. Mathematical audit and exact replay do not constitute an exhaustive priority search or external peer review.

No private chat exports, local environment, browser downloads, or credentials are included in this repository.

[Conditional entropy proofs and exact checks](research/conditional-entropy/) · [Distance and relative entropy for nested clock laws](research/nested-clock-laws.md)

[November research source archives and their verification commands](archive/2026-11-originals/).

[October 2026 research sources and verification code](research/2026-10/README.md).
