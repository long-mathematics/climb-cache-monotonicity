# Poisson occupancy and slice matching for CLIMB

December 2, 2026, updated December 3.

Reviewed repository baseline: [a75b0ba3853edecf0f30cb6df457ad3829c8ff49](https://github.com/long-mathematics/climb-cache-monotonicity/commit/a75b0ba3853edecf0f30cb6df457ad3829c8ff49).

The [revised paper](../paper/climb_cache_monotonicity.pdf) incorporates the conditional matching argument and adds Proposition 15.1. The general unconditioned derivative remains open.

## Purpose and provenance

Adam Guetz's [Cycles of Luce Permutations Along a Temperature Path](https://learnedresponselabs.github.io/papers/luce_cycles_temperature_path.html), particularly its two-arrival conditioning and uniform deadline matchings, prompted this examination of clock augmentation across the related projects. Guetz credits Long for the conditional matching lemma in the Luce model. The identities proved here use elementary conditioning and slice augmentation; none requires the paper's cycle asymptotics or critical-window arguments.

The [central clock note](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_augmentation_and_gamma_races.md) records the Luce and Gamma-race algebra. The [research handoff](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/notes/clock_research_handoff.md) locates the cross-project work. This note supplies the different augmentation appropriate to CLIMB's stationary law.

The classical antecedents are [Neal's slice sampling](https://arxiv.org/abs/physics/0009028), [Andersen and Diaconis's auxiliary-variable permutation sampler](https://numdam.org/item/JSFS_2007__148_4_5_0/), and [Zhong's one-sided constrained matching samplers](https://arxiv.org/abs/2112.13456), especially Section 2. The proposed contribution is a CLIMB application and any consequences subsequently proved.

## 1. The stationary injection law

There are $`N`$ items with strengths $`\lambda_i\gt 0`$ and $`C`$ occupied positions, with $`1\le C\le N`$. An injection $`\phi`$ assigns an item to each position $`r=1,\ldots,C`$. For fixed positive exponents $`b_r`$, write

```math
w_b(\phi)=\prod_{r=1}^C\lambda_{\phi(r)}^{b_r}.
```

```math
\pi_b(\phi)=\frac{w_b(\phi)}{Z_b},
\qquad
Z_b=\sum_{\psi\text{ injective}}w_b(\psi).
```

Standard CLIMB has $`b_r=r`$. This product law is the starting point in the [manuscript](../paper/climb_cache_monotonicity.tex) and [transport note](zipf/transport.tex). The direction in which positions are drawn on a cache diagram does not affect the statements, provided the exponent assigned to each position is kept consistent.

### Proposition 1: conditioned Poisson occupancy

Fix any $`t\gt 0`$. Let $`Z_i`$ be independent Poisson variables with means $`t\lambda_i`$. Condition on their multiset of values consisting of one copy of each of $`1,\ldots,C`$ and $`N-C`$ zeros. Let $`\phi(r)`$ identify the item with count $`r`$. Its conditional law is exactly $`\pi_b`$ for $`b_r=r`$.

**Proof.** The count vector associated with $`\phi`$ has $`Z_{\phi(r)}=r`$ and zero elsewhere. Its probability is

```math
e^{-t\sum_i\lambda_i}
\frac{t^{C(C+1)/2}}{\prod_{r=1}^C r!}
\prod_{r=1}^C\lambda_{\phi(r)}^r.
```

The first two factors are the same for every injection. Dividing by the sum over injections proves the claim. There is no extra factor for the zero counts: a count vector already assigns values to labelled items. If zero positions are artificially labelled, their common multiplicity cancels as well.

The argument also covers distinct positive integer exponents by conditioning on that count multiset. Repeated positive integer exponents require a uniform assignment of the corresponding indistinguishable count classes to labelled positions. The slice construction below handles arbitrary positive real exponents directly.

### Relation to several arrivals

Let $`S_{i,r}`$ be the $`r`$th arrival of an independent Poisson process of rate $`\lambda_i`$, and set $`S_{i,0}=0`$. The event $`Z_i=r`$ is

```math
S_{i,r}\le t\lt S_{i,r+1}.
```

Conditional on $`Z_i=r`$, its $`r`$ arrival times before $`t`$ are the ordered values of $`r`$ independent uniforms on $`(0,t)`$. This conditional distribution is independent of $`\lambda_i`$. Arrival times at different levels of one item share the same process and therefore cannot be replaced by independent Gamma variables.

This gives a count-conditioned Poisson representation of CLIMB. It does not identify CLIMB with a Plackett-Luce permutation or with the ordering of independent Gamma variables. Rejection sampling the required occupancy histogram can be extremely inefficient.

## 2. A slice representation for every positive exponent vector

Given an injection $`\phi`$ with law $`\pi_b`$, draw independent auxiliary variables

```math
U_r\mid\phi\sim\mathrm{Unif}(0,\lambda_{\phi(r)}^{b_r}).
```

For a realized vector $`u`$, define the eligible set $`A_r(u)`$ to consist of items $`i`$ satisfying $`u_r\lt \lambda_i^{b_r}`$. Endpoints can be ignored because the auxiliary variables have continuous distributions.

### Proposition 2: uniform conditional matching

Conditional on $`U=u`$, the injection is uniform over all injections satisfying $`\phi(r)\in A_r(u)`$ at every position.

**Proof.** With counting measure on injections and Lebesgue measure on auxiliary variables, the joint density is

```math
\pi_b(\phi)\prod_{r=1}^C
\frac{\mathbf 1(0\lt u_r\lt \lambda_{\phi(r)}^{b_r})}
{\lambda_{\phi(r)}^{b_r}}
\quad =
\frac{1}{Z_b}\prod_{r=1}^C
\mathbf 1(0\lt u_r\lt \lambda_{\phi(r)}^{b_r}).
```

Every compatible injection has the same density. At an auxiliary vector generated from a current state there is at least one compatible injection, namely that state.

### Proposition 3: sequential exact sampling of the conditional law

Order the item strengths from largest to smallest. Since $`b_r\gt 0`$,

```math
i\in A_r(u)\quad\Longleftrightarrow\quad\lambda_i\gt u_r^{1/b_r}.
```

Each eligible set is a prefix of this common order. The sets are nested, including when strengths tie. Order the positions as $`r_1,\ldots,r_C`$ by nondecreasing eligible-set size. At step $`j`$, assign a uniformly chosen unused item from $`A_{r_j}(u)`$.

This procedure samples the conditional law in Proposition 2 exactly.

**Proof.** Every earlier eligible set is contained in the present one. Thus exactly $`j-1`$ previously chosen items belong to $`A_{r_j}(u)`$, regardless of the choices made earlier. The number of available items at that step is

```math
|A_{r_j}(u)|-j+1.
```

Feasibility ensures this number is positive. Every compatible injection consequently receives probability

```math
\prod_{j=1}^C\frac{1}{|A_{r_j}(u)|-j+1}.
```

This probability is constant over compatible injections, proving uniformity. The same proof gives their number as the product of these denominators.

A simple implementation explicitly maintains eligible sets and unused labels. A faster implementation can sort strengths, locate prefix lengths, and maintain an indexed set of available labels. Correctness should first be checked independently of any optimization.

### Consequence: a reversible sampler

Alternating the auxiliary-variable draw and the uniform matching update is a two-block Gibbs sampler for the displayed joint law. Its marginal transition kernel on injections is reversible with stationary law $`\pi_b`$.

Every pair of injections has positive transition probability. Indeed, the event

```math
U_r\lt \min_i\lambda_i^{b_r}
\quad\text{for all }r
```

has positive probability from every state and makes every injection eligible. There are also positive self-transition probabilities. Hence the finite chain is irreducible and aperiodic. These observations establish convergence to the stationary law; they do not provide a useful uniform mixing bound when strengths or exponents vary.

### Occupancy after removing a set of labels

Let $`X`$ be the occupied set. In the row order above write $`d_j=\lvert A_{r_j}\rvert-j+1`$. Removing a set $`S`$ from every eligible prefix preserves nesting. The ratio of the two injection counts gives

```math
\Pr(X\cap S=\varnothing\mid U=u)
=\prod_{j=1}^{C}\max\left(0,1-\frac{\lvert A_{r_j}\cap S\rvert}{d_j}\right).
```

For disjoint sets $`S,T`$ the joint avoidance probability is bounded by the product of their individual avoidance probabilities. This follows factor by factor from $`\max(0,1-x-y)\le\max(0,1-x)\max(0,1-y)`$ for $`x,y\ge0`$. Distinct occupancy indicators consequently have nonpositive conditional covariance. The random thresholds contribute a second covariance when conditioning is removed. [Exact enumeration through six labels](../scripts/check_slice_avoidance.py)

## 3. The monotonicity question remains separate

The [current research status](../README.md) distinguishes unrestricted global log-gap, radial, and log-radial conjectures from results proved [through capacity six](capacity6/). The [capacity-six transport obstruction](zipf/transport.tex) rules out a particular restricted certificate cone. A global slice move is a possible alternative framework, but its existence does not prove a derivative sign.

For example, temper strengths to $`\lambda_i^\beta`$ and hold an observable $`H(\phi)`$ fixed. Direct differentiation gives

```math
\frac{d}{d\beta}\mathbb E_\beta H
\quad =
\mathrm{Cov}_\beta\left(H,\sum_{r=1}^C b_r\log\lambda_{\phi(r)}\right).
```

A monotonicity argument must establish the sign of the covariance for the exact cache observable and parameter path under study. If request weights or the observable itself also depend on $`\beta`$, their derivative contributes an additional term.

Two checks prevent an invalid transfer of a simpler argument:

- Conditioning on the Poisson count histogram in Proposition 1 creates dependence between item counts. Independence of the unconditioned clocks cannot be used after this conditioning.
- CLIMB does not inherit the symmetric LRU occupancy derivative kernel. The transport note gives an explicit $`N=3,C=2`$, strengths $`(1,2,3)`$ example with the proposed symmetric quantities equal to $`37/384`$ and $`38/384`$.

The eligible prefixes also depend on both the current state and the auxiliary variables. Pointwise nesting of prefixes in a parameter is insufficient to construct an order-preserving coupling of the full Gibbs chains.

## 4. Exact finite verification

An independent rational-arithmetic enumeration on December 2, 2026 checked the identities before this note was drafted:

| Check | Finite coverage | Result |
|---|---|---|
| Poisson histogram law | $`N=3,4`$, every $`1\le C\le N`$, three rational strength profiles, three values of $`t`$: 63 conditional laws and 711 assignment probabilities | Exact agreement |
| Slice conditional uniformity | 63 models using three positive integer exponent profiles | Exact agreement |
| Sequential matching sampler | All 3,411 open threshold cells, with 1,989 feasible cells and 9,180 compatible-assignment probabilities | Exact agreement |

The strength profiles were consecutive positive integers, powers of three, and the first $`N`$ entries of $`(1/2,5/3,7/2,13/3)`$. The times were $`1/3,1,5/2`$. Exponents were $`(1,\ldots,C)`$, all twos, and the first $`C`$ entries of $`(3,1,4,2)`$. In each row, all open cells between consecutive values of $`\lambda_i^{b_r}`$ were tested. The omitted cell boundaries have probability zero.

These finite checks supplement the proofs. They establish no monotonicity sign and no mixing rate. The [canonical exact verifier](https://github.com/long-mathematics/luce-tsetlin-permutations/blob/main/scripts/review/check_clock_augmentation.py) is retained with the central Luce clock program and reproduces these checks.

## 5. Open computational and proof questions

**First task: package an exact stationary sampler.** Read this note, the stationary-law section of the manuscript, and the transport obstruction. Implement the two Gibbs blocks using exact rationals for finite verification and a separate numerical interface for simulation. Preserve position/exponent conventions explicitly.

Completion criteria:

1. Independently enumerate injection weights and every feasible threshold cell for small catalogues, including tied strengths and repeated exponents.
2. Verify the sequential conditional probabilities, row sums of the integrated transition matrix in small rational models, and detailed balance against $`\pi_b`$.
3. Record the implementation, seed policy for numerical runs, and reproducible verification output. Distinguish exact checks from Monte Carlo diagnostics.
4. Document that the algorithm changes the sampling method, without changing the target stationary law or establishing rapid mixing.

**Second task: seek a narrowly specified monotonicity certificate.** Choose one parameter path and observable, write its derivative exactly, and investigate a conditional covariance identity or a coupling on the nested-prefix matchings. Use the [verified capacity-six cases](capacity6/) as controls before studying higher capacities.

Completion requires either a proved sign under explicit hypotheses, or a reproducible obstruction to the proposed new method. A sampler, positive numerical derivatives, or a coupling that does not preserve the required order is insufficient. The [submission record](../SUBMISSION.md) identifies the version containing the proved conditional result.
