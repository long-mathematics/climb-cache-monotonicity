# CLIMB cache monotonicity through capacity six

[Revised proof, 13 pages](RESEARCH_NOTE.pdf) · [LaTeX source](RESEARCH_NOTE.tex) · [Original December 5 bundle](CLIMB_Zipf_Certificates_2026-12-05.zip) · [December 7 verification report](verification.json)

For a cache of six items and **any catalogue of more than six items**, multiply the strengths of the most popular items above a fixed cut by a common factor. At every nonuniform ordered positive vector, the hit probability has strictly positive derivative with respect to the logarithm of this factor, for every proper cut. The same holds at smaller capacities by [the earlier proof](../zipf/transport.pdf). For Zipf requests, the hit rate increases strictly with the exponent, including from the uniform endpoint where the derivative itself vanishes.

The new move transfers one exponent unit from the larger to the smaller of two powers in the same block when their difference is at least two. Pairing the two slot orders produces a squared strength difference times a polynomial with nonnegative coefficients. This explains why the earlier [closed-set obstruction](../zipf/results/transport_obstruction.json) is compatible with the result. The obstruction only applies when all transfers must cross the cut.

## Replay

Use standard Python 3.10 or later from the repository root. No optimizer, downloaded data or network connection is needed.

```sh
make capacity6-check
```

To write the complete report separately and compare it with the committed file, run

```sh
python3 research/capacity6/audit.py --probes --out /tmp/climb-replay.json
diff -u research/capacity6/verification.json /tmp/climb-replay.json
```

The [audit driver](audit.py) checks the archive digest, internal CRCs, manifest, complete case list, witness digests and original verification records. It reads the JSON data directly and never executes code from the ZIP. The [solver-independent verifier](verify_expanded.py) works on one witness at a time. Omitting `--probes` skips only the optional placement comparisons. The verifier rejects disabled assertions. [Regression tests](test_audit.py) exercise reversed and illegal moves, malformed weights, missing transfers and small maximal-support cases.

For the additional comparisons and counterexamples, use Python with [python-flint 0.9.0](../../requirements.txt).

```sh
python3 research/capacity6/compare_masses.py
python3 research/capacity6/check_examples.py
latexmk -norc -pdf -no-shell-escape -outdir=build research/capacity6/RESEARCH_NOTE.tex
```

## Proof audit, December 7

### Finite certificates

| Support size | Cuts | Positive transfers | Across the cut |
|---:|---:|---:|---:|
| 7 | 6 | 103,751 | 95,663 |
| 8 | 7 | 337,646 | 303,693 |
| 9 | 8 | 646,508 | 575,185 |
| 10 | 9 | 672,256 | 591,701 |
| 11 | 10 | 386,484 | 343,406 |
| 12 | 11 | 101,140 | 91,932 |
| **Total** | **51** | **2,247,785** | **2,001,580** |

- **Normalization.** The coefficient of a normalized orbit average is the total mass over its distinct monomials. Repeated powers still label distinct rows. The verifier enumerates overlap matchings, sums scores over upper subsets and attaches labels using the two block factorials. [A separate comparison](compare_masses.py) uses the original per-exponent stabilizer calculation for all 63 kernels.
- **Conservation.** Every witness uses positive integers. Exact multiset differences identify each edge. The net outgoing mass matches the entire reconstructed dictionary, including zero net flow at intermediate states. There are 1,366,878 nonzero masses across the 51 cases. The within-block totals are 147,762 lower and 98,443 upper. Reflection would reverse balancing moves, so each complementary cut was checked separately.
- **Strictness.** Every case includes a cross-block move. At support seven, a set containing labels 1 and N straddles every proper cut. One assignment in the orbit puts the unequal extremes in the two distinguished slots. Its positive contribution survives averaging, even with ties elsewhere.
- **Previously obstructed case.** At support 12 and cut 1, the original 507 edges comprise 459 cross-block and 48 lower-block moves. They route 39,797,049,600 units. The complementary cut uses 606 edges.
- **Independent evaluation.** For each case the orbit sum and a labelled-placement dynamic program agree at the descending integers and the descending powers of two. All 102 integer comparisons were positive. These checks complement the polynomial identities.
- **Support 13.** In equation (11), swapping ordinary slots of equal reduced power cancels their opposite scores. The three remaining slots produce two straddling differences. For every cut the audit also expands the right side in block orbits, assigning the remaining labelled slots to blocks, and compares every coefficient with the matching calculation. All 12 identities agree.

### Results at arbitrary capacity

The large-exponent argument uses the extra distinct label needed for a miss. Its minimum energy costs an additional log of the capacity plus one. The normalized hit-and-request partition sum is strictly above one at every finite exponent, which gives strict signs at the displayed large-exponent thresholds. At zero, the derivative vanishes. Differentiating the joint Gibbs law three times and keeping the variance and cubic range tied to the same mean gives the bound in equation (22). The smaller closed interval in (23) has a strict sign at its right endpoint.

For the probabilistic reduction, [Choe, Oxley, Sokal and Wagner, Theorem 10.2](https://arxiv.org/pdf/math/0202034#page=64) supplies stability of the occupied-set polynomial. [Borcea, Brändén and Liggett, Theorem 4.9](https://arxiv.org/pdf/0707.2340#page=24) supplies conditional negative association. The fixed rank and a last-label coupling give positive association in Gale order. The remaining condition (U) concerns the assignments **given** the occupied set. The two-level proof uses the Gaussian-binomial product and a cancellation in the derivative. Moving a single coordinate between two levels can create a third level, so this proof does not imply (U) in general.

The mixed covariance in (29) was recomputed as 5589/868624 by rational enumeration. The archived rowwise counterexample was reproduced with exact weights and 200-bit Arb logarithms. The [two additional examples](check_examples.py) certify failure of a proposed averaging shortcut and of an extension to uneven ranks. None contradicts CLIMB monotonicity.

**Open scope.** The general Zipf problem beyond capacity six still has an intermediate-exponent gap. The stronger all-catalogue cumulative-prefix condition is established through capacity five. Balancing preserves additive-gap positivity without generally preserving cumulative prefixes.

### Earlier certificate families

The December 7 replay of the earlier checks used a separate export of the [unchanged baseline](https://github.com/long-mathematics/climb-cache-monotonicity/tree/7ae3c934f1d36e4ff5e536b0338e217347740415). No historical result files were overwritten in the repository.

| Check | Reproduced evidence |
| --- | --- |
| [Base suite](../../Makefile) | 60 primitive kernels and 2,711,745 nonzero coefficients, plus the injection, exact, structural, extension and slice checks |
| [Whole-catalogue replay](../../results/whole_gap_recheck.log) | All 91 derivatives through catalogue size seven. The full log matched byte for byte, with 83,951,246 nonzero coefficients and no negatives. |
| [Original transport](../zipf/README.md) | 42 witnesses, 95,020 transfers, 114 exact point checks and the original closed-set obstruction |
| [Three-level catalogues and rays](../global_paths/) | 6,082,362 nonzero falling-factorial coefficients, 35 independent points, 36 linear coefficients, 23 Stirling identities and all 72 selected rays |
| [Zipf prefixes](../zipf/results/dirichlet.json) | All 45 pairs through catalogue size ten, with 7,593,090 positive proper prefixes. All coefficient digests and independent checks matched. |
| [Further runs](../zipf/results/dirichlet_n11_partial.json) | Catalogue size 11 at capacities 1–7 and size 12 at capacities 5–6. The nine distinct cases reproduced 29,053,395 positive proper prefixes. These checks do not cover all capacities at either size. |

The earlier [reproduction commands](../zipf/README.md#reproduce) cover the prefix and transport checks. For all nine additional cases, run the following command from the repository root.

```sh
python3 research/zipf/certify_dirichlet.py --max-n 1 \
  --extra 11:1 11:2 11:3 11:4 11:5 11:6 11:7 12:5 12:6 --out /tmp/climb-extra.json
```

## Regeneration from the historical source

The ZIP preserves the original input files, including the original wording of the note. Use the revised PDF above for the audited exposition. To regenerate all flows, start in a Git clone with the pinned commit and use a separate Python environment with NumPy 2.3.5, SciPy 1.17.0 and python-flint 0.9.0. The baseline kernel generator imports FLINT even though the portable witness replay does not need it.

```sh
work=$(mktemp -d)
git clone -q --no-hardlinks . "$work/base"
git -C "$work/base" checkout -q --detach 7ae3c934f1d36e4ff5e536b0338e217347740415
python3 -m zipfile -e research/capacity6/CLIMB_Zipf_Certificates_2026-12-05.zip "$work"
src="$work/climb_zipf_research_2026-12-05"
python3 "$src/reproduce_capacity6.py" --repo "$work/base" --out-dir "$work/new"
python3 research/capacity6/verify_expanded.py "$work"/new/expanded-6-*.json --require-capacity 6
python3 "$src/support/rowwise_counterexample.py"
```

The December 7 regeneration used CPython 3.13.18 and the versions above. All 51 regenerated witnesses passed. All mass digests, positive masses and state counts matched. Of the 51 ordered edge lists, 42 matched the original lists exactly. The remaining nine used different feasible flows. The regenerated set had 2,292,148 transfers. The theorem and table use the original witnesses.

This is an AI-assisted mathematical and computational audit. No external peer review, exhaustive priority search or formal verification is claimed.
