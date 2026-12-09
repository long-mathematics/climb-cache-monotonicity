# Exploratory permanent dynamic programming

These optional C++17 programs compute tagged ranks, conditional entropies, and energy derivatives numerically. They are research diagnostics, not certificate verifiers. The exact certificates are in `../entropy_exact/` and do not depend on this code.

## Compile

From this directory:

```sh
g++ -O3 -std=c++17 entropy_dp_probe.cpp -o entropy_dp_probe
g++ -O3 -std=c++17 entropy_group_dp.cpp -o entropy_group_dp
```

No external C++ libraries are required.

## General subset DP

Input consists of whitespace-separated cases of the form:

```text
C x_1 x_2 ... x_C
```

The x values are **logarithmic fields**, not strengths. The law is proportional to exp(sum_i x_i B_i) on permutations B of 1,...,C. For example:

```sh
printf '3 0 1 2\n' | ./entropy_dp_probe
```

Multiple cases may be provided in one stream. The program emits one JSON object per case. It sorts fields increasingly and subtracts a common center. Output tags follow that sorted order, not the original label order. Input capacity must satisfy 1<=C<=22.

The forward/backward subset computation uses O(C*2^C) work and O(2^C) principal storage.

## Repeated-field DP

Input consists of cases of the form:

```text
G field_1 multiplicity_1 ... field_G multiplicity_G
```

Each pair describes a group of labels with the same logarithmic field. The total capacity C is the sum of multiplicities. Example:

```sh
printf '2 0 5 0.6931471805599453094 10\n' | ./entropy_group_dp
```

This approximates the C=15 five-strength-1/ten-strength-2 obstruction. Use the exact Python certificate for its rigorous sign; the decimal log(2) input here is exploratory.

Output groups are sorted by field. Each returned row describes one tagged **individual** from that group, not the group's total occupation probability. Principal state count is product_g(m_g+1), and work is O(G times that product). Input limits are 1<=G<=20, positive multiplicities, total C<=2000, and no more than 20 million states.

## JSON output

Both programs return `rows`, with one entry per sorted tag or field class:

| Field | Meaning |
|---|---|
| `mu`, `var` | Mean and variance of tagged rank R |
| `q` | Probabilities q_r, in rank order r=1,...,C |
| `H` | Conditional Shannon entropies H_r of the remaining labelled assignment, in natural units |
| `A` | mu+Cov(R,log q_R) |
| `covH` | Cov(R,H_R) |
| `D` | mu+Cov(R,x dot B), computed through conditional expected energy |
| `quad` | sum_r K_r*max(H_(r+1)-H_r,0)^2 |
| `bound` | A-sqrt(var*quad), a numerical evaluation of the sufficient quadratic bound |

The subset program also returns centered sorted `x`. The grouped program returns centered sorted `groups`, total `n`, and `states`.

The top-level `logZ` and `E` use a normalized energy with the maximum permutation energy subtracted. They are not the original unnormalized partition function and mean energy. This constant shift cancels from conditional entropies and covariances. The grouped partition function includes the labeled multiplicity factorials. See [DP_AUDIT.md](DP_AUDIT.md) for the reconstruction proof.

Floating-point cancellation is material for very small probabilities, near-zero covariances, and derivative differences at tied fields. The programs provide no interval guarantee. No universal inequality follows from successful sampled cases.
