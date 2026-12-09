## 1. Requested-rank formulation

Let $R$ be the stationary rank of the requested item. Then

$$
H_C(x)=\Pr_x(R\le C).
$$

For each rank $r$, define

$$
P_r(x)
=
\sum_{\sigma\in S_N}
x_{\sigma_r}
\prod_{s=1}^N x_{\sigma_s}^{N-s}.
$$

Equivalently,

$$
P_r(x)
=
\operatorname{per}\left(x_i^{N-s+\mathbf 1_{s=r}}\right)_{s,i=1}^N .
$$

Then

$$
H_C(x)=
\frac{\sum_{r\le C}P_r(x)}
     {\sum_{r=1}^N P_r(x)}.
$$

Thus

$$
D_mH_C\ge0
$$

is equivalent to

$$
\boxed{
\left(D_m\sum_{r\le C}P_r\right)
\left(\sum_rP_r\right)
-
\left(\sum_{r\le C}P_r\right)
\left(D_m\sum_rP_r\right)
\ge0.
}
$$

Since

$$
D_m\sum_rP_r
$$

is just the prefix elasticity of the full requested-rank partition function, this is exactly a stochastic monotonicity statement for the requested rank distribution.

## 2. Pairwise rank MLR is false, so the proof must be cumulative

A tempting stronger route would be to prove

$$
D_m\log P_r\ge D_m\log P_s
\qquad(r<s).
$$

That would imply $D_mH_C\ge0$ immediately. But it is false.

Already for $N=3$, $m=2$, and $x_1=x_2=\lambda,\ x_3=1$, one obtains

$$
P_1(\lambda)=2\lambda(\lambda^3+\lambda^2+1),
$$

$$
P_2(\lambda)=2\lambda^2(\lambda^2+2),
$$

$$
P_3(\lambda)=2\lambda^2(2\lambda+1).
$$

The middle rank can grow faster than the first rank. So the correct target is not rankwise MLR but the weaker cumulative inequality

$$
\sum_{r\le C,s>C}
\left[
(D_mP_r)P_s-P_r(D_mP_s)
\right]\ge0.
$$

That is the exact prefix derivative numerator.

## 3. The correct coefficient-positivity formulation

Introduce ordinary gap variables

$$
g_i=x_i-x_{i+1}\quad(1\le i<N),
\qquad
g_N=x_N,
$$

so that

$$
x_i=g_i+g_{i+1}+\cdots+g_N.
$$

The prefix derivative positivity would follow from the stronger polynomial statement:

$$
\boxed{
\mathcal N_{N,C,m}(g)
:=
\left(D_m\sum_{r\le C}P_r\right)
\left(\sum_rP_r\right)
-
\left(\sum_{r\le C}P_r\right)
\left(D_m\sum_rP_r\right)
}
$$

has nonnegative coefficients as a polynomial in

$$
g_1,\dots,g_N.
$$

This is exactly analogous to the gap-variable strategy used in the recent transposition-rule proof of $\mathrm{Cost}\le \mathrm{OPT}+1$, whose technical core is also a sign-eliminating injection for a constrained multivariate polynomial.

For our problem, the coefficient statement is stronger than pointwise positivity, but it is the right kind of object: it has survived the low-dimensional symbolic checks, while the naive MLR strengthening already fails.

## 4. A rigorous subcase: $N=3$

For $N=3$, the prefix derivative positivity can be proved completely.

Let

$$
x_1\ge x_2\ge x_3>0.
$$

For $C=2,m=1$, direct simplification gives

$$
\mathcal N_{3,2,1}
=
2x_1x_2x_3
(x_1^2-x_2x_3)(x_2+x_3)(x_1+x_2+x_3)^2.
$$

Since $x_1\ge x_2\ge x_3$, we have

$$
x_1^2\ge x_2x_3,
$$

so this is nonnegative.

For $C=2,m=2$,

$$
\mathcal N_{3,2,2}
=
2x_1x_2x_3
(x_1+x_2)(x_1x_2-x_3^2)(x_1+x_2+x_3)^2,
$$

which is again nonnegative.

The remaining $C=1$ cases are less pleasantly factorized in the original $x_i$, but after setting

$$
x_1=g_1+g_2+g_3,\qquad
x_2=g_2+g_3,\qquad
x_3=g_3,
$$

the numerators have only nonnegative coefficients. Hence

$$
D_mH_C\ge0
$$

for all $C,m$ when $N=3$.

## 5. A rigorous subcase: equal-tail bottom-up segment

There is also a clean all-$N$ theorem.

Assume

$$
x_1=\cdots=x_m=\lambda,
\qquad
x_{m+1}=\cdots=x_N=1,
\qquad
\lambda\ge1.
$$

Let $A=\{1,\dots,m\}$, $B=\{m+1,\dots,N\}$, and let

$$
A_C(\sigma)=\#\{A\text{-items in the first }C\text{ positions}\}.
$$

The binary $A/B$-skeleton has weight

$$
\lambda^{M(\sigma)},
$$

where

$$
M(\sigma)=\#\{(a,b)\in A\times B:a\text{ appears before }b\}.
$$

Both $M$ and $A_C$ are increasing in the binary prefix order. Therefore, under the measure proportional to $\lambda^M$,

$$
\frac{d}{d\lambda}\mathbb E_\lambda[A_C]\ge0
$$

and

$$
\mathbb E_\lambda[A_C]\ge \mathbb E_1[A_C]=\frac{mC}{N}.
$$

In this equal-tail case,

$$
H_C(\lambda)
=
\frac{\lambda\,\mathbb E_\lambda[A_C]+C-\mathbb E_\lambda[A_C]}
     {m\lambda+N-m}.
$$

Differentiating gives

$$
H_C'(\lambda)
=
\frac{
N\mathbb E_\lambda[A_C]-mC
+
(\lambda-1)(m\lambda+N-m)
\frac{d}{d\lambda}\mathbb E_\lambda[A_C]
}
{(m\lambda+N-m)^2}.
$$

Both terms in the numerator are nonnegative, so

$$
\boxed{H_C'(\lambda)\ge0.}
$$

Thus prefix log-gap monotonicity is proved for the equal-tail bottom-up segments.

## 1. Correct target: translated prefix doubling

Let

$$
x_1\ge \cdots \ge x_N>0
$$

be unnormalized request weights. The CLIMB stationary law is

$$
\pi_x(\sigma)=\frac{1}{Z(x)}
\prod_{r=1}^N x_{\sigma_r}^{N-r},
$$

as in the note’s detailed-balance formula.

For cache size $C$,

$$
H_C(x)=
\Pr_{\pi_x,I\sim x}\{I\text{ is in one of the first }C\text{ list positions}\}.
$$

Fix a prefix

$$
A=\{1,\dots,m\}.
$$

Define

$$
x^{(\theta)}=(\theta x_1,\dots,\theta x_m,x_{m+1},\dots,x_N).
$$

The prefix log-gap derivative positivity conjecture is

$$
\frac{d}{d\theta}H_C(x^{(\theta)})\ge0
\qquad(\theta\ge1).
$$

The Cauchy-style finite-step replacement is:

$$
\boxed{
H_C(x^{(\theta^2)})\ge H_C(x^{(\theta)})
\qquad\text{for every }\theta\ge1
}
$$

but crucially this must hold after **every translated baseline** $x$, not only from the uniform vector.

If translated doubling holds, then full monotonicity follows by halving. For $1\le a<b$, set $q=b/a$. Applying translated doubling repeatedly gives

$$
H_C(x^{(b)})
\ge H_C(x^{(a q^{1/2})})
\ge H_C(x^{(a q^{1/4})})
\ge \cdots
\to H_C(x^{(a)}).
$$

So translated doubling would indeed prove prefix log-gap monotonicity, and therefore log-radial monotonicity.

## 2. But translated doubling is not weaker

Let

$$
G(t)=H_C(x^{(e^t)}).
$$

Translated doubling says

$$
G(2t)\ge G(t)
\qquad(t\ge0)
$$

for every translated baseline.

Apply this with baseline $x^{(e^s)}$. Then

$$
H_C(x^{(e^{s+2t})})
\ge
H_C(x^{(e^{s+t})}).
$$

Let $t\downarrow0$. This gives

$$
G'(s)\ge0.
$$

Thus:

$$
\boxed{
\text{translated doubling}
\Longleftrightarrow
\text{prefix log-gap derivative positivity}.
}
$$

So the Cauchy idea is not a shortcut unless the finite-step inequality has a simpler proof than the derivative inequality.

## 3. The finite-step two-copy form

The finite-step inequality has a useful exact form.

A joint state is

$$
\omega=(\sigma,I),
$$

where $I$ is the requested item. Its weight is

$$
W_x(\omega)
=
x_I\prod_{r=1}^N x_{\sigma_r}^{N-r}.
$$

Let

$$
J(\omega)=1
$$

mean that $I$ is cached. Scaling the prefix $A$ by $\theta$ multiplies $W_x(\omega)$ by

$$
\theta^{U(\omega)},
$$

where

$$
U(\omega)
=
\mathbf 1_{\{I\le m\}}
+
\sum_{\sigma_r\le m}(N-r).
$$

Thus

$$
H_C(x^{(\theta)})
=
\frac{\sum_\omega J(\omega)W_x(\omega)\theta^{U(\omega)}}
     {\sum_\omega W_x(\omega)\theta^{U(\omega)}}.
$$

The doubling inequality

$$
H_C(x^{(\theta^2)})\ge H_C(x^{(\theta)})
$$

is equivalent to

$$
\sum_{\substack{\omega\text{ hit}\\ \eta\text{ miss}}}
W_x(\omega)W_x(\eta)
\theta^{U(\omega)+U(\eta)}
\left(\theta^{U(\omega)}-\theta^{U(\eta)}\right)
\ge0.
$$

Negative terms are exactly the pairs satisfying

$$
\omega\text{ hit},\qquad
\eta\text{ miss},\qquad
U(\eta)>U(\omega).
$$

Using

$$
\theta^{U(\eta)}-\theta^{U(\omega)}
=
(\theta-1)
\sum_{q=U(\omega)}^{U(\eta)-1}\theta^q,
$$

each negative contribution becomes a triple

$$
(\omega,\eta,q),
\qquad
\omega\text{ hit},\quad
\eta\text{ miss},\quad
U(\omega)\le q<U(\eta).
$$

This is the Cauchy buffer. It contains strictly more information than the infinitesimal marked-slot version.
