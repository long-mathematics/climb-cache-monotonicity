# Conditional entropy in the CLIMB permutation-energy problem

Research note and reproducible certificates, December 8, 2026.

Read [the PDF](pdf/climb_conditional_entropy.pdf) or its [LaTeX source](pdf/climb_conditional_entropy.tex). The note develops the conditional-entropy route suggested by the Quicksort work. **The unrestricted permutation-energy inequality (U), and the full CLIMB conjecture, remain open.**

## Claim ledger

| Claim | Status and scope |
|---|---|
| Tagged-rank log-concavity | Analytic proof for every capacity and every field vector in the Gibbs law on permutations of 1,...,C. In the cache application this is conditional on a fixed occupied set; it does not include an uncached atom at zero. |
| Scalar half-margin | Analytic proof: for every positive log-concave q on 1,...,C, A(q)=E[R]+Cov(R,log q_R) >= mu-sqrt(mu(mu-1)) > 1/2. The constant 1/2 is sharp. The proof uses the published monotone varentropy theorem and a decomposition at a mode. |
| Entropy and threshold identities | Analytic proofs of D_j=A(q)-Cov(R,H_R), the positive threshold-weight representation, and the resulting quadratic lower bound. Nonnegativity of the quadratic bound for every staircase Gibbs law is **unproved**. |
| Cases completed by this entropy argument | A tag whose untagged fields all coincide, all tags at capacity three, a tag at the center of a symmetric untagged field profile, and the minimum tag in every field vector (t,0,...,0,d) with C>=3 and t<=0<d. In the last family, the geometric-complement inequality is proved and gives Cov(R,H_R)<0 and D_tag>A(q)>1/2. This is a theorem for that tagged coordinate; no conclusion for all coordinates of the family is inferred. |
| Stronger covariance caps | **False**, with an exact C=15 two-level certificate: Cov(R,H_R)>0.55 while mu-sqrt(mu(mu-1))<0.513. The example itself satisfies U. |
| Conditional entropy convexity; conditional energy concavity | **False**, with exact C=4 certificates. |
| Single-trough conditional entropy for arbitrary multilevel profiles | **False**, with an exact C=10 minimum-tag certificate. The single-trough argument remains restricted to the proved special family. |
| Remaining proof targets | Cov(R,H_R)<=A(q); minimum-tag entropy covariance <=0 for arbitrary field vectors together with ordering of energy gradients; and a possible entropy-oscillation bound for maximum tags. These are explicitly **open** in the note. |

No novelty claim or external peer-review claim is made. Inequality (U) is a sufficient condition for the cited all-capacity power-path and Zipf conclusions, not a claimed equivalent of every CLIMB log-gap inequality.

## Exact replay

The [exact directory](entropy_exact/README.md) uses Python 3.10 or later and only the standard library. From the bundle root run:

```sh
python entropy_exact/verify_staircase_identities.py
python entropy_exact/verify_entropy_covariance_obstruction.py
python entropy_exact/verify_entropy_shape_obstructions.py
python entropy_exact/verify_entropy_trough_obstruction.py
python entropy_exact/build_certified_results.py
```

The first script checks 34 tagged laws across eight selected profiles, enumerating 5,942 permutations through capacity seven. It compares the direct derivative and entropy expression as exact log-linear forms, checks tagged log-concavity and the threshold identities with rational arithmetic, and verifies selected inequalities with rigorous enclosures. Three truncated-geometric examples illustrate the sharp half-margin. These finite checks supplement the analytic proofs; they do not prove U in general.

The four obstruction certificates use integer weights, rational probabilities, and rational logarithm enclosures. Their full parameters and exact rational outward bounds are in:

- [Certified obstruction results (JSON)](entropy_exact/certified_obstruction_results.json)
- [Certified obstruction results (text)](entropy_exact/certified_obstruction_results.txt)
- [Single-trough obstruction (JSON)](entropy_exact/entropy_trough_obstruction_result.json)
- [Staircase identity results (JSON)](entropy_exact/staircase_identity_results.json)

The supplied PDF was compiled with Tectonic. An optional rebuild command from the bundle root is `tectonic --outdir pdf pdf/climb_conditional_entropy.tex`.

To rebuild the PDF with a TeX installation, run from the bundle root:

```sh
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=pdf pdf/climb_conditional_entropy.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=pdf pdf/climb_conditional_entropy.tex
```

## Exploratory code

The two optional C++ permanent DPs are in [exploratory](exploratory/README.md), with compile commands, exact input/output conventions, and a [gauge and reconstruction audit](exploratory/DP_AUDIT.md). They use floating-point arithmetic. Their sampled signs and numerical extrema are not proof premises. No binaries or large search logs are included.

## Pinned research sources

- **CLIMB:** [`dc2efc75acc6d360ccea99a03b51998e7da208cf`](https://github.com/long-mathematics/climb-cache-monotonicity/tree/dc2efc75acc6d360ccea99a03b51998e7da208cf), especially [Section 5 of the capacity-six supplement](https://github.com/long-mathematics/climb-cache-monotonicity/blob/dc2efc75acc6d360ccea99a03b51998e7da208cf/research/capacity6/RESEARCH_NOTE.tex) and its [claim ledger](https://github.com/long-mathematics/climb-cache-monotonicity/blob/dc2efc75acc6d360ccea99a03b51998e7da208cf/AUDIT.md).
- **Quicksort:** [`2353e8a6e41417c44eef77fc1f7422348e9d5c78`](https://github.com/long-mathematics/quicksort-conjectures/tree/2353e8a6e41417c44eef77fc1f7422348e9d5c78), particularly the conditional-mixture, Gaussian-criterion, and split-response research notes cited in the manuscript.
- **Published scalar input:** Melbourne and Palafox-Castillo, *A discrete complement of Lyapunov's inequality and its information theoretic consequences*, [DOI 10.1214/22-AAP1919](https://doi.org/10.1214/22-AAP1919), [arXiv:2111.06997](https://arxiv.org/abs/2111.06997).
