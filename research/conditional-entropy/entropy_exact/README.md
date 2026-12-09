# Exact conditional-entropy checks for staircase Gibbs permutations

This directory contains reproducible finite checks and four certified counterexamples to stronger candidate inequalities. It does not prove the unrestricted CLIMB inequality U. Every asserted sign in the certificates uses exact rational enclosures; exploratory floating-point searches are not used as proof.

## Model and identities

Let B be a permutation of 1,...,C. For positive strengths a_i, give B weight product_i a_i**B_i and write x_i=log(a_i). For a tagged coordinate j define R=B_j, q_r=Pr(R=r), mu=E[R], H_r=H(B | R=r), and

D_j = E[B_j] + Cov(B_j, x dot B).

The exact identity is

D_j = A(q) - Cov(R,H_R),

where A(q)=mu+Cov(R,log(q_R)). Define threshold weights

K_r = sum_{k<=r}(mu-k)q_k, 1<=r<C.

They obey K_r>=0, sum_r K_r=Var(R), and Cov(R,H_R)=sum_r K_r(H_(r+1)-H_r). Cauchy–Schwarz therefore gives the quadratic lower bound

D_j >= A(q) - sqrt(Var(R) * sum_r K_r * max(H_(r+1)-H_r,0)**2).

The last inequality holds for any finite q,H once the displayed identity is valid. Positivity of its right-hand side for every staircase Gibbs law remains a separate question.

## Run

Python 3.10 or later is sufficient. No third-party libraries or network access are required.

```sh
python verify_staircase_identities.py
python verify_entropy_covariance_obstruction.py
python verify_entropy_shape_obstructions.py
python verify_entropy_trough_obstruction.py
python build_certified_results.py
```

Run from this directory or pass absolute paths to the scripts. Imports resolve relative to the script directory. Results are written beside the scripts.

## What is verified

`verify_staircase_identities.py` enumerates 5,942 permutations across eight selected profiles of capacities two through seven, giving 34 tagged laws. Rational strengths are first scaled to positive integers. This common scale adds a constant to the energy and leaves all relevant covariances unchanged.

The checks establish, on these finite instances:

- Exact normalization and positivity of each q; exact tagged log-concavity.
- Decreasing q for minimum-field tags and increasing q for maximum-field tags.
- Exact equality of direct D with its conditional-entropy expression, represented as rational linear combinations of logarithms.
- Exact threshold/Stein identity and exact equality of sum K with Var(R).
- The scalar bound A(q)>=mu-sqrt(mu*(mu-1)), certified by rational logarithm and square-root enclosures.
- D>1/2 and a quadratic margin >1/2 for the selected laws only.

The uniform profile is a normalization control. The other profiles include unequal rational strengths, repeated strengths, the C=4 shape obstructions, and a seven-label irregular profile. The complete parameters, rational probabilities, K weights, log-linear expressions, and outward enclosures are in `staircase_identity_results.json`.

### Scalar sharpness

For the truncated geometric distribution q_r proportional to rho**(r-1), 1<=r<=N,

mu = 1/(1-rho) - N*rho**N/(1-rho**N),

Var(R) = rho/(1-rho)**2 - N**2*rho**N/(1-rho**N)**2,

A(q) = mu + log(rho)*Var(R).

The verifier certifies three decreasing values of A approaching 1/2, approximately 0.5175564230, 0.5016750574, and 0.5008354381. Each profile is positive and log-concave with equality in every interior log-concavity inequality.

The limiting sharpness argument is elementary: first let N tend to infinity at fixed rho<1, then let rho increase to one. The expression

1/(1-rho) + rho*log(rho)/(1-rho)**2

tends to 1/2. A sufficiently large finite truncation approximates it arbitrarily closely. This shows that a universal lower constant strictly larger than 1/2 is impossible for positive log-concave probability sequences.

## Certified obstructions

`certified_obstruction_results.json` and its text companion contain the full parameters and rational enclosures.

1. **Absolute conditional-entropy covariance bounds fail.** At C=15, with five strengths 1 and ten strengths 2, tag a strength-2 label. Exact enumeration of the 3,003 possible high-position subsets gives
   Cov(R,H_R)>0.55, while mu-sqrt(mu*(mu-1))<0.513. Thus both the proposed cap 1/2 and the proposed cap b(mu) fail. The rank law is positive and log-concave, and D>10, so this does not contradict U.

2. **Conditional entropy need not be convex.** At C=4, strengths (1,1,1,2), tag a strength-1 label. The second difference at rank 2 is
   log(154/169)+(131/1001)log(2)<0.

3. **Conditional energy need not be concave.** At C=4, strengths (1,1,1,4), tag a strength-1 label. The corresponding energy second difference is
   (313/13041)log(4)>0.

4. **Conditional entropy need not have a single trough.** At C=10, fields log(3/2) times (0,0,0,1,2,2,2,2,3,4), tag a minimum-field label. Enumeration of 25,200 color assignments with integer weights gives H_6-H_5>0.0570052636 and H_7-H_6<-0.0014815039. Thus the profile increases and then decreases. The standalone result is also saved in `entropy_trough_obstruction_result.json`.

## Exact arithmetic

`exact_log.py` encloses logarithms by the rational series

log(y)=2*sum_{k>=0} z**(2*k+1)/(2*k+1), z=(y-1)/(y+1).

First y is reduced to [1,2), so 0<=z<1/3. The omitted tail is bounded by its first denominator times a geometric series. Log(2) uses z=1/3. Negative powers of two are handled with reversed interval endpoints. Square roots are enclosed with integer square roots after multiplication by an exact decimal scale.

All decimal strings in the result files are rounded outward. The obstruction report additionally gives their exact rational endpoints. The log-linear equality tests do not use numerical enclosures: their rational coefficients cancel identically.
