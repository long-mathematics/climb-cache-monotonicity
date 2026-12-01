# Zipf monotonicity research

Post-submission research, November 30, 2026. The manuscript submitted as Hexagon **2612.00041v1** is unchanged. These results have not received independent human peer review.

[Proof note](progress.pdf) · [LaTeX source](progress.tex) · [Literature/status check](LITERATURE.md)

For Zipf strengths `p_i = i^(-alpha)`, increasing `alpha` is a log-radial path. Vanichpun's 2005 Conjecture 8.9 asks whether CLIMB's miss probability strictly decreases for every `1 <= C < N` over the entire interval `alpha >= 0`. A targeted search found no published resolution; **apparently still open** is the appropriate status. At the uniform endpoint the derivative is zero, which is compatible with strict monotonicity on the interval.

## New results

1. **Every exponent, every capacity for N <= 10.** The hit-rate derivative is strictly positive for every `alpha > 0`, `2 <= N <= 10`, and `1 <= C < N`. A finite Dirichlet-sum certificate handles the intermediate range as well as both endpoints. It extends the submitted manuscript's complete-catalogue range from seven to ten.
2. **Every fixed capacity, sufficiently large catalogues.** Fix any `C`. On every compact subset of `(0,1)` avoiding `1/2, 1/3, ..., 1/(C+1)`, the derivative is strictly positive for all sufficiently large `N`, uniformly in the exponent. The proof controls differentiated errors in three asymptotic regimes. It does not give an explicit catalogue threshold, does not allow `C` to grow with `N`, and does not cover the excluded exponents or `alpha >= 1`.

The second result is not confined to nearly uniform strengths: for every fixed positive exponent the ratio of the largest to smallest strengths is `N^alpha`, which diverges. Neither result settles arbitrary `N,C`, nor does it establish radial monotonicity for general strength vectors.

## Why integer ranks help

Represent each integer rank by its prime factorization, with a variable `X_p = p^(-alpha)` for each prime. The derivative numerator becomes a finite sum

$$D(\alpha)=\sum_{k=1}^L c_k m_k^{-\alpha},\qquad m_1<\cdots<m_L,$$

where each coefficient is an integer linear combination of logarithms of primes. Its total coefficient sum is zero. Write `S_k = c_1 + ... + c_k`. Summation by parts gives

$$D(\alpha)=\sum_{k<L}S_k\bigl(m_k^{-\alpha}-m_{k+1}^{-\alpha}\bigr).$$

Nonnegative proper prefixes, with at least one positive, therefore prove positivity for **all** positive exponents. Every proper prefix is strictly positive in the 45 audited cases. Establishing this prefix property for arbitrary `N,C` is a concrete sufficient route to the full conjecture. A negative prefix would defeat this certificate; it would not by itself be a counterexample to monotonicity.

| Catalogue size N | Capacities checked | Strictly positive proper prefixes |
|---:|---:|---:|
| 2 | 1 | 1 |
| 3 | 1–2 | 25 |
| 4 | 1–3 | 144 |
| 5 | 1–4 | 1,877 |
| 6 | 1–5 | 7,008 |
| 7 | 1–6 | 133,643 |
| 8 | 1–7 | 475,540 |
| 9 | 1–8 | 1,689,995 |
| 10 | 1–9 | 5,284,857 |
| **Total** | **45 pairs** | **7,593,090** |

The 45 final prefix vectors vanish exactly. There are no negative or unresolved prefixes. Polynomials, prime valuations, product ordering and cumulative integer coefficient vectors use exact integer arithmetic. Logarithmic linear forms use rigorous **160-bit Arb interval enclosures**, with a pass only when the whole interval is positive. This is a computer-assisted proof, not sampling of the exponent.

The coefficient hashes in [dirichlet.json](results/dirichlet.json) serialize increasing integer products as `product:comma-separated-log-prime-coefficients\n`, with primes in the recorded order. Hashes identify the tables; exhaustive sign checks establish the result.

## Independent checks and exploratory evidence

- [Independent verification](results/independent_checks.json): complete polynomial comparisons against direct enumeration in all 15 pairs with `N <= 6`; independent set-partition inclusion-exclusion at two integer prime-variable substitutions for all 45 certified pairs (90 probes). The latter probes audit the implementation, not replace the full prefix certificate.
- [Additional initial prefix runs](results/additional_prefix_runs.json): the same sufficient condition also passed for `(N,C) = (11,5), (11,6), (11,7), (12,5), (12,6)`. These initial runs are retained as progress but are outside the independently audited 45-case theorem and its coefficient hashes.
- [Numerical derivative search](results/numerical_search.json): 798 parameter points at capacities 5, 6, 7, 8, 9, 10, 12; catalogue sizes `C+2`, `2C`, `10C`; exponents from 0.001 to 100, including reciprocal thresholds and nearby values. No negative samples. This uses ordinary floating-point arithmetic and is evidence only.

## Reproduce

From the repository root, using Python 3.10 or newer and `python-flint==0.9.0` (the repository requirement):

```sh
python research/zipf/certify_dirichlet.py --max-n 10
python research/zipf/verify_dirichlet.py

# Optional additional cases; substantially greater time and memory:
python research/zipf/certify_dirichlet.py --max-n 1 \
  --extra 11:5 11:6 11:7 12:5 12:6 \
  --out research/zipf/results/additional_replay.json

# Optional floating-point search, requiring NumPy:
python research/zipf/search_zipf.py

# Build the research note, not the submitted manuscript:
latexmk -pdf -outdir=work/zipf-build research/zipf/progress.tex
```

The certificate generator fails if any prefix is negative or unresolved, if all proper prefixes vanish, or if the total coefficient vector is nonzero. Raising precision can resolve an uncertain sign; it cannot repair a genuinely negative prefix.

## Remaining targets

- Prove or disprove the product-prefix condition for unbounded `N,C`.
- Treat the reciprocal transition exponents in the large-catalogue theorem with differentiated logarithmic asymptotics.
- Control the summable Zipf regime `alpha >= 1` at arbitrary capacity and the finite catalogue sizes left between endpoint results.
- Extract explicit, computable catalogue thresholds from the analytic bounds.

The near-uniform and eventual theorems still do not join into a global arbitrary-capacity proof. Keep these research notes separate from `paper/` until a manuscript revision or follow-up is warranted.
