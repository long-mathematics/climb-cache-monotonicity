# Zipf monotonicity research

The November 30 proof notes supplied the certificates for Sections 13–14 of the [December 3 manuscript](../../paper/climb_cache_monotonicity.pdf). The revised paper also proves the derivative sign at each reciprocal transition. [Hexagon version history](../../SUBMISSION.md)

[New transport proof and obstruction](transport.pdf) · [Earlier Dirichlet/large-catalogue note](progress.pdf) · [Literature/status check](LITERATURE.md)

For Zipf strengths $`p_i=i^{-\alpha}`$, increasing $`\alpha`$ is a log-radial path. Vanichpun's 2005 Conjecture 8.9 asks whether CLIMB's miss probability strictly decreases for every $`1 \le C \lt N`$ over the entire interval $`\alpha \ge 0`$. A targeted search found no published resolution; **apparently still open** is the appropriate status. At the uniform endpoint the derivative is zero, which is compatible with strict monotonicity on the interval.

## December 7 update

The [capacity-six supplement](../capacity6/) proves strict log-gap monotonicity for all positive nonuniform catalogues at capacity six. Its 51 witnesses allow balancing within each block. The previous obstruction below applies only to cross-block moves. The stronger cumulative-prefix result for arbitrary catalogue sizes still reaches capacity five.

## December 3 results

1. **Cumulative positivity for every catalogue size through capacity five.** The [new transport proof](transport.pdf) verifies a stronger polynomial identity for every required support. It proves the Zipf cumulative-coefficient condition for all $`N \gt C`$, $`C \le 5`$, and extends general log-gap, radial and log-radial monotonicity from capacity four to **capacity five**, without restricting the strengths or catalogue size. It uses 42 exact integer-flow certificates with 95,020 positive transfers. The revised paper deduces nonnegative additive-gap coefficients from the same transfers.
2. **Every exponent and every capacity through catalogue size ten.** The hit-rate derivative is strictly positive for every $`\alpha \gt 0`$, $`2 \le N \le 10`$, and $`1 \le C \lt N`$. A finite Dirichlet-sum certificate handles the intermediate range as well as both endpoints. It extends v1’s complete-catalogue range from seven to ten.
3. **Every fixed capacity, sufficiently large catalogues.** Fix any $`C`$. On every compact subset of $`(0,1)`$ avoiding $`1/2,1/3,\ldots,1/(C+1)`$, the derivative is strictly positive for all sufficiently large $`N`$, uniformly in the exponent. The proof controls differentiated errors in three asymptotic regimes. The revised proof adds pointwise positivity at each reciprocal transition and at $`\alpha=1`$. The resulting theorem holds for every fixed $`0\lt \alpha\le1`$. The catalogue threshold depends on capacity and exponent.

The third result is not confined to nearly uniform strengths: for every fixed positive exponent the ratio of the largest to smallest strengths is $`N^\alpha`$, which diverges. The arbitrary-capacity cumulative condition and Vanichpun's Conjecture 8.9 remain unresolved. No counterexample to either was found.

## Transport proof and the obstruction to cross-block moves alone

Group primitive-kernel monomials by permutations within the upper and lower blocks. A permitted transfer moves one exponent unit from an upper-block slot to a lower-block slot. Its averaged monomial difference is nonnegative on ordered strengths and has nonnegative cumulative coefficients along every ordered exponential path. Exact conservation of the **total orbit masses**, including the orbit multiplicities, supplies the polynomial identity.

The [42 certificates](results/transport_certificates.json), reflection symmetry, and the manuscript's analytic maximal-support formula cover all 105 primitive kernels through capacity five. The [separate verifier](verify_transport.py) checks every one of the 95,020 positive transfers and every conservation identity without calling the flow solver. It also performs 114 exact integer-point comparisons against an independently constructed labelled-placement formula. The [compressed witness archive](results/transport_witnesses.tar.gz) makes the identities available for direct replay.

**The restricted transfer condition is false at capacity six.** At $`(C,m,\ell)=(6,12,1)`$, a forward-closed set of 5,048 exponent states has net mass $`39{,}916{,}800=11!\gt 0`$, impossible for a nonnegative transport with no outgoing edges. The [exact witness](results/transport_obstruction.json) includes nine generators and all 310 nonzero masses. Its [independent verification](results/transport_verification.json) reconstructs the set and sum without using maximum flow.

This is **not** a counterexample to cumulative positivity, the derivative sign, or Conjecture 8.9. General closed sets of exponent partitions need not coincide with thresholds for actual Zipf products. An unrestricted proof needs a more flexible decomposition or more of the special rank structure.

The new note also proves the cumulative condition analytically at capacity one, proves positivity in two product-threshold bands at every capacity, and shows that the disjoint-placement contribution satisfies the condition at every capacity.

## Relation to the concurrent LRU extension

Vanichpun's thesis labels the **LRU** Zipf conjecture as **8.2** and the **CLIMB** conjecture as **8.9**. The [published LRU paper](https://hexagonmath.org/abs/2612.00064v1) proves the LRU power-family result. Its argument uses a symmetric occupancy-sensitivity kernel. That identity fails for CLIMB already at $`N=3, C=2`$, strengths $`(1,2,3)`$: the two candidate kernel values are $`37/384`$ and $`38/384`$. The new proof note and verifier include the exact calculation. This prevents a direct substitution of the LRU argument; it does not disprove CLIMB monotonicity. The LRU extension is not a premise of the results here.

## Why integer ranks help

Represent each integer rank by its prime factorization, with a variable $`X_p=p^{-\alpha}`$ for each prime. The derivative numerator becomes a finite sum

```math
D(\alpha)=\sum_{k=1}^L c_k m_k^{-\alpha},\qquad m_1\lt \cdots\lt m_L,
```

where each coefficient is an integer linear combination of logarithms of primes. Its total coefficient sum is zero. Write $`S_k=\sum_{j=1}^k c_j`$. Summation by parts gives

```math
D(\alpha)=\sum_{k\lt L}S_k\bigl(m_k^{-\alpha}-m_{k+1}^{-\alpha}\bigr).
```

Nonnegative proper prefixes, with at least one positive, therefore prove positivity for **all** positive exponents. Every proper prefix is strictly positive in the 45 audited cases. Establishing this prefix property for arbitrary $`N,C`$ is a concrete sufficient route to the full conjecture. A negative prefix would defeat this certificate; it would not by itself be a counterexample to monotonicity.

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

- [Independent verification](results/independent_checks.json): complete polynomial comparisons against direct enumeration in all 15 pairs with $`N \le 6`$; independent set-partition inclusion-exclusion at two integer prime-variable substitutions for all 45 certified pairs (90 probes). The latter probes audit the implementation, not replace the full prefix certificate.
- [Additional initial prefix runs](results/additional_prefix_runs.json): the same sufficient condition also passed for $`(N,C) = (11,5), (11,6), (11,7), (12,5), (12,6)`$. These initial runs are retained as progress but are outside the independently audited 45-case theorem and its coefficient hashes.
- [Numerical derivative search](results/numerical_search.json): 798 parameter points at capacities 5, 6, 7, 8, 9, 10, 12; catalogue sizes $`C+2`$, $`2C`$, $`10C`$; exponents from 0.001 to 100, including reciprocal thresholds and nearby values. No negative samples. This uses ordinary floating-point arithmetic and is evidence only.
- [Further complete Dirichlet runs](results/dirichlet_n11_partial.json): $`N=11`$, capacities 1–7, with exact coefficients, coefficient-table hashes and rigorous 160-bit Arb prefix signs. The full $`N=11`$ capacity range is not claimed. These runs are separate from the transport proof.
- [Larger threshold screening](results/threshold_search.json): 201 product cuts in each of seven cases, namely $`N=11, C=8,9,10`$ and $`N=12, C=7,8,9,10`$. No negative sample among 1,407 cuts; values between sampled cuts are not certified. Reproduce with [search_thresholds.py](search_thresholds.py), which requires NumPy and substantial memory for the largest cases.

## Reproduce

From the repository root, using Python 3.10 or newer and `python-flint==0.9.0` (the repository requirement):

```sh
# Verify the published transport witnesses without solving a flow problem:
mkdir -p work/zipf-transport
tar -xzf research/zipf/results/transport_witnesses.tar.gz -C work/zipf-transport
python research/zipf/verify_transport.py --certificate-dir work/zipf-transport

# Optionally regenerate all 42 certificates:
python research/zipf/certify_transport.py --max-capacity 5 \
  --certificate-dir work/zipf-transport

# Expected nonzero exit: reproduce the exact restricted-cone obstruction:
python research/zipf/certify_transport.py --case 6:12:1 \
  --out work/transport-obstruction.json

latexmk -pdf -outdir=work/zipf-build research/zipf/transport.tex
```

The earlier Dirichlet and numerical checks remain reproducible separately:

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

- Prove or disprove the product-prefix condition at arbitrary capacity, beyond the all-catalogue result through capacity five.
- Determine whether the [expanded transport](../capacity6/) works at capacity seven and beyond. Within-block balancing already handles the capacity-six obstruction.
- Prove estimates uniform across shrinking neighborhoods of the reciprocal transitions.
- Close the intermediate-exponent gap in the summable Zipf regime $`\alpha\gt 1`$ at arbitrary capacity and the finite catalogue sizes left between endpoint results.
- Extract explicit, computable catalogue thresholds from the analytic bounds.

The near-uniform and eventual theorems still do not join into a global arbitrary-capacity proof. The source and PDF of each submitted version are identified in the [submission record](../../SUBMISSION.md).
