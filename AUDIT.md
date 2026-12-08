# Proof audit and claim ledger

Initial audit: November 26, 2026. Independent follow-up audit and revision: November 30, 2026. Author: Christopher D. Long. The current manuscript consolidates recovered October and November drafts. The proofs were read line by line, key identities rederived, and independent implementations written before comparison with the recovered later code. This is a mathematical and computational audit within the research workflow, not a report of external peer review.

## December 7 research supplement

[Audited note](research/capacity6/RESEARCH_NOTE.pdf) · [Proof checks and limitations](research/capacity6/) · [Full replay](research/capacity6/verification.json)

| Result | Evidence | Scope |
| --- | --- | --- |
| Strict log-gap monotonicity at capacity six | 51 exact balances, including both complementary cuts, and 12 maximal-support identities. A seven-label support containing the strongest and weakest labels proves strictness. | Every nonuniform positive vector and every proper cut, for all catalogue sizes above six. Includes radial, power and Zipf paths. |
| Effective Zipf intervals | Entropy and shifted partition bounds at large exponents. Uniform-point Hessian and a third-derivative estimate at small exponents. | Every proper cache. There can still be a middle interval. |
| Gale association and the permutation criterion | Conditional negative association gives a monotone coupling at the last label. A Gaussian-binomial argument proves the coordinate inequality at two levels. | The multilevel inequality is sufficient and unproved. No unrestricted Zipf conclusion follows. |

The earlier closed-set obstruction still rules out cross-block-only transport. Balancing within blocks does not guarantee cumulative Dirichlet prefixes. Historical claims below refer to their dated versions.

## December 3 revision

| Result | Evidence | Scope |
| --- | --- | --- |
| Additive-gap coefficients and strict log-gap derivatives | Each directed transport is a positive average of a monomial times $`p_i-p_j`$ for $`i\lt j`$. Substitution by additive gaps gives nonnegative coefficients. The 42 witnesses supply 95,020 verified transfers. | All strengths and catalogue sizes through capacity five, including supports 8–10. The capacity-six closed-set obstruction applies to the restricted transport. |
| Three strength levels | The grouped falling-factorial expansion has 6,082,362 nonzero coefficients and zero negatives. | Arbitrary positive multiplicities through capacity nine. |
| Zipf monotonicity | 7,593,090 rigorous positive proper prefixes. At fixed capacity the differentiated partition sums give positive limits at all reciprocal transitions, including $`\alpha=1`$. | Full exponent range for $`N\le10`$. The large-catalogue theorem covers each fixed $`0\lt \alpha\le1`$ and gives pointwise signs at the transitions. |
| Conditional occupancy | Counting nested-prefix injections after removing forbidden labels gives the avoidance product. Direct enumeration checked 32,362 avoidance counts and 315,194 disjoint-set comparisons across 618 feasible prefix profiles. | Any positive row exponents on every feasible slice. The unconditioned derivative remains open in general. |

The [manuscript](paper/climb_cache_monotonicity.pdf) gives the proofs in Sections 13–15. The [research verification instructions](research/zipf/README.md) and [three-level checks](research/global_paths/README.md) reproduce the certificate calculations.

## November 30 claim ledger for v1

| Claim | Status and evidence | Limits |
|---|---|---|
| CLIMB stationary product law | Established background; detailed-balance proof included | Finite positive request probabilities; stationary performance |
| Inclusion probabilities ordered like strengths | Transposition bijection; strict when strengths differ and $`0\lt C\lt N`$ | Positive row exponents |
| Tied-floor scaling and floor paths | Analytic induction audited; odds recursion and derivative regrouping rederived; 150 exact checks | Lower block must be tied and minimal; empty/full caches constant |
| Unique uniform minimum | Proved; also follows directly from inclusion order and rearrangement | Not advertised as the main novelty |
| Repeated-zero per-item bound | Coester's injection adapted with explicit inverse; 212,401 exhaustive input checks | Strict level inversions only; zeros are not artificially ranked |
| Sharp factor-two static miss ratio | Statewise matching plus per-item bound; permanent expansion proves sharpness for each fixed N > C | Standard CLIMB, same-capacity static comparator |
| Tempered ratio $`\le 1+1/\beta`$ | Convexity inequality applied to per-item bound; 180 exact comparisons include integer β | $`\beta\ge1`$; requests fixed; no temperature-monotonicity conclusion |
| Finite-support lifting | Exact grouping by union of hit and miss supports; six larger-catalogue checks | Fixed C needs all supports C+1 through 2C+1 |
| Strict log-gap monotonicity, $`C\le4`$, all N | Computer-assisted proof: all 60 required kernels; 2,711,745 nonzero coefficients; no negatives | General C remains open |
| Radial and log-radial monotonicity, $`C\le4`$ | Chain rule and increasing log-gaps; strict away from uniform | Floor theorem also proves two-level cases at every C |
| Nonnegative log-gap derivatives, all $`N\le7`$ | Original whole-polynomial checker replayed: 91 derivatives, 83,951,246 nonzero coefficients, no negatives | Includes C=5,6 only for these finite catalogue sizes; does not prove all-N capacity five |
| Maximal-support kernel positivity | Explicit analytic positive decomposition; 20 exact polynomial identities checked | Handles no-overlap family, not all kernels |
| First two non-baseline gap layers | Analytic matching-moment calculation independently rederived; 310 linear and 1,048 quadratic coefficients checked | Does not control degree-three-or-higher layers |
| Capacity-five certificates at supports 6,7 | Original sources and historical records recovered; not a premise of the main theorem | Supports 8,9,10 remain uncertified in this release; no all-N C=5 claim |
| Near-uniform log-gap monotonicity, all capacities and positive real exponents | Analytic support-by-support first-derivative proof; neighborhood independent of N | Existence of a neighborhood, not an explicit numerical radius or a global result |
| Eventual log-radial monotonicity, all capacities and positive real exponents | Finite-exponential-sum proof, including tied maxima; 110 exact asymptotic checks | Threshold depends on the fixed vector and model; intermediate range remains open |
| Quadratic response at uniformity | Exact Gibbs covariance derivation; 350 covariances and 45 directional coefficients checked | Fixed finite N; does not alone imply a catalogue-uniform neighborhood |
| Quantitative strict factor-two bound | Nonnegative baseline coefficient gives an explicit deficit; 15 full remainder polynomials checked | Positive strengths and standard CLIMB |
| Global unrestricted log-gap/radial/log-radial monotonicity | Open | Local and eventual results are not promoted to global theorems |
| Arbitrary two-placement disjointness log-gap monotonicity | Open | Single-request floor theorem does not prove it |
| Monotonicity in cache temperature with requests fixed | Open in this work | A decreasing upper bound is not a monotonicity proof |

## Proof issues resolved or explicitly prevented

1. **Repeated exponents remain labelled.** Partition functions count injective assignments of labelled rows. Treating equal exponents as an unlabelled set would change multiplicities in the request partition and certificates.
2. **Floor paths coalesce.** For example, the paths from $`(4,2,1)`$ and $`(4,2,3/2)`$ meet when the floor reaches 2. They are not a global foliation by disjoint leaves. Strict decrease only holds on the nontrivial interval for a nonuniform vector and $`0\lt C\lt N`$.
3. **The floor induction uses a tied minimum block.** It cannot be applied at an arbitrary interior log-gap cut. The theorem therefore does not settle general log-gap monotonicity by itself.
4. **Repeated zero words need a different active set.** The inverse uses $`\lbrace j\rbrace\cup\lbrace a:L\lt \lvert\widetilde w_a\rvert\le U\rbrace`$. Using the full closed length interval when L=0 would incorrectly include untouched zeros. The exchange step is nonempty because its step index is at least 2.
5. **Finite-cache CLIMB is not the front-C marginal of a full Transposition list.** Its exponents are $`C,\ldots,1,0,\ldots,0`$. The new consequence is obtained by adapting Coester's map, not by assuming equality of these two laws.
6. **Support components require their own checks.** Nonnegative coefficients of a whole derivative polynomial after gap substitution do not imply nonnegativity of every support component. The fresh verifier checks the primitive kernels separately.
7. **The number 2 is not a bound for arbitrary request/cache exponent combinations.** For a one-slot law with cache exponent $`\beta\lt 1`$ and ordinary requests, strengths $`(1,\varepsilon)`$ give an unbounded static-miss ratio as $`\varepsilon\to0`$. The paper supplies the exact expression.
8. **Capacity-five scope was overstated in one historical summary.** The actual structural draft covers supports 6,7 and analytically 11; it explicitly leaves 8,9,10. Version 1 retained the narrower statement. The December transport proof supplies the missing supports.

## Exact counterexamples

- **Ordinary majorization:** for C=3 and the probability vectors $`p=(4/5,9/50,1/100,1/100)`$ and $`q=(9/10,2/25,1/100,1/100)`$, q majorizes p, but $`H(p)-H(q)=\frac{7229787433884}{15346933948827845}\gt 0`$. This is an exact example of a previously known failure, not a novelty claim.
- **Individual exponent-shape positivity:** C=3, support 6, split 1, shape $`(4,3,1,0,0,0)`$ contributes −6 to the coefficient of $`x_1^4 x_2^3 x_3`$. The complete primitive kernel has coefficient +234 there. A proof must permit compensation between shapes.
- **Ranking uncached zeros:** the recovered October draft gives a strict-level versus artificial-rank counterexample; the current theorem avoids artificial order among uncached labels.

## Verification mechanics

The primary orbit generator and direct F/G reference use different combinatorial constructions. Both use FLINT for exact polynomial arithmetic. Thus agreement is meaningful implementation evidence but is not a formally verified proof assistant development. Coefficient signs and integer multiplicities are the computational theorem's trusted finite calculation. SHA-256 hashes provide integrity records, not mathematical proof by themselves.

The floor theorem and repeated-zero injection are analytic proofs. Their finite checks supplement the arguments and do not establish universal quantifiers by extrapolation. Real exponents in the floor theorem are covered analytically; the exact rational test suite deliberately uses integral exponents to avoid numerical approximations.

The initial release's `make check` also passed in a fresh CPython 3.13.18 environment with python-flint 0.9.0 after its first CPython 3.14 run. The November 30 replay used CPython 3.14 and python-flint 0.9.0; the current machine-readable certificate metadata records that replay environment.

## Attribution and priority

Coester's Algorithm 1 is credited precisely. The only adaptation claimed for that argument is repeated zero lengths and the resulting finite-cache consequences. The standard CLIMB law, non-Schur behavior and previous eventual-Zipf result are credited to earlier work. The audit checked these primary sources and the current Coester version but did not establish exhaustive priority for every consequence. A specialist literature review remains appropriate before a journal submission.

## November 30 follow-up audit

All sections of the consolidated manuscript were reread, including the floor induction, strictness, the repeated-zero forward map and inverse, the statewise matching inequality, the sharpness expansion, support lifting, maximal-support pairing, orbit multiplicities, and both gap-layer moment calculations. No fatal defect was found in these arguments. The checks below are supplementary evidence, not external peer review or formal verification.

- `make check` was replayed with Python 3.14 and python-flint 0.9.0. All 60 coefficient-table hashes match the prior release, with 2,711,745 nonzero coefficients and no negatives. The injection, rational and structural outputs agree with the prior records.
- The larger whole-catalogue replay also passed: 91 derivative polynomials, 83,951,246 nonzero coefficients, and no negatives for all proper cuts with $`2\le N\le7`$ and $`1\le C\lt N`$.
- The near-uniform proof was generalized analytically to arbitrary positive real row and request exponents. It groups labelled support contributions before collecting real powers, so it does not silently assume polynomiality or integer exponents. A finite family of positive first gap derivatives supplies one neighborhood independent of N. A subset containing the extreme labels supplies strictness at every cut.
- The quadratic response formula was independently derived directly from the covariance of occupancy and assigned exponent at uniformity.
- The eventual theorem handles tied maxima explicitly. Its derivative claim uses finite exponential sums with controlled differentiated remainders, not unjustified differentiation of a generic asymptotic estimate.
- The factor-two bound is now strictly improved for every fixed positive vector by retaining its positive baseline coefficient; equality with the static cache occurs only at uniformity.
- `scripts/check_extensions.py` checks 240 generalized first derivatives, 12 generalized maximal-support identities, 350 uniform covariances, 45 quadratic directional coefficients, 15 strict-miss remainder polynomials, 55 rational-exponent near-uniform derivatives and 110 eventual asymptotics. None is used to infer a universal statement by sampling.
- Citation review added the earlier Zipf conjecture and relevant 2026 LRU, Transposition and CLOCK context. See `LITERATURE.md` for source versions, queries, exclusions and limitations.

The user confirmed partial human understanding and CC BY 4.0 for submission. The manuscript now discloses AI assistance and distinguishes it from human checking. Historical archive files remain unchanged. The unrestricted global radial and log-radial questions are not solved by this revision.
