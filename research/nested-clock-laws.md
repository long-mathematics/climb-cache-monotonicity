# Distance and relative entropy for nested clock laws

## 3. The information-theoretic viewpoint gives an immediate addition to our clock work

This connection is particularly concrete.

One ingredient in the Kakeya argument compares a true dependent law with a product law. If an event $E$ has probability one under $P$, then

$$
D_{\mathrm{KL}}(P\Vert Q)\ge \log\frac1{Q(E)}.
$$

The source uses this to measure the information required for a coupling to remain inside a support that independent draws rarely hit.

Our [CLIMB clock-augmentation note](https://github.com/long-mathematics/climb-cache-monotonicity/blob/main/research/clock_augmentation.md) already supplies an unusually tractable setting: conditional on the auxiliary thresholds, the assignment is uniform over injections into nested eligible sets.

Here we can compute the conditioning cost exactly.

### Exact dependence bound for nested eligible sets

Let

$$
A_1\subseteq A_2\subseteq\cdots\subseteq A_C,
\qquad a_j=|A_j|\ge j.
$$

Let $P$ be the uniform law on feasible injections $x_j\in A_j$. Let $Q$ be the law of independent choices

$$
X_j\sim\operatorname{Unif}(A_j).
$$

Write $E$ for the event that all choices are distinct.

Since every tuple in $\prod_jA_j$ has the same $Q$-probability,

$$
P=Q(\,\cdot\mid E).
$$

Nesting makes the probability of $E$ especially simple. Given distinct choices at the first $j-1$ positions, exactly $j-1$ labels in $A_j$ have been used. Therefore

$$
Q(E)
=
\prod_{j=1}^{C}
\left(1-\frac{j-1}{a_j}\right).
$$

It follows that

$$
\boxed{
d_{\mathrm{TV}}(P,Q)
=
1-
\prod_{j=1}^{C}
\left(1-\frac{j-1}{a_j}\right)
}
$$

and

$$
\boxed{
D_{\mathrm{KL}}(P\Vert Q)
=
-\sum_{j=1}^{C}
\log\left(1-\frac{j-1}{a_j}\right).
}
$$

In particular,

$$
d_{\mathrm{TV}}(P,Q)
\le
\sum_{j=1}^{C}\frac{j-1}{a_j}.
$$

If every eligible set has size at least $A$, then

$$
\boxed{
d_{\mathrm{TV}}(P,Q)
\le \frac{C(C-1)}{2A}.
}
$$

This gives a precise regime in which conditional matching is close to independent row choices:

$$
C=o(\sqrt A).
$$

### Why this helps our program

It turns a qualitative statement—“the matching constraint should be weak in a sufficiently dilute window”—into an explicit error estimate.

The natural applications are local windows in the Luce deadline-matching representation, independence peeling, and approximations in which one wants to replace a small constrained assignment by independent draws. The first task in each application is to establish a useful lower bound on eligible-set sizes.

Two details must remain visible.

**First, $Q$ is the product of uniform laws on the eligible sets.** It need not be the product of $P$’s own marginals. The displayed KL formula measures divergence from that specified product reference law.

**Second, random auxiliary thresholds can retain dependence.** Conditional decoupling does not imply unconditional independence after averaging over a shared threshold vector $U$.

Nevertheless, if $a_j(U)\ge A$ outside an event of probability $\delta$, the augmented true law and the corresponding mixture of independent-row laws satisfy

$$
d_{\mathrm{TV}}
\le
\delta+\frac{C(C-1)}{2A}.
$$

That is already a useful, checkable input for a larger approximation argument. It requires no acceptance of the Kakeya headline theorem.

### What it does for CLIMB monotonicity

It could simplify a conditional covariance analysis in a sufficiently dilute regime. Establishing the sign of the relevant covariance remains a separate step; a small approximation error helps only when there is a quantified positive margin.

The current [CLIMB repository](https://github.com/long-mathematics/climb-cache-monotonicity/blob/main/README.md) also sharpens where to aim: its post-submission transport work now reaches capacity **five**, while the submitted paper retains capacity four. The documented capacity-six obstruction rules out a particular restricted transport method. Any new certificate architecture should be tested against those capacity-six cases.

[Exact finite examples](verify_nested_clock_laws.py) enumerate nested eligible sets and verify the injection probability, total variation and likelihood ratio.
