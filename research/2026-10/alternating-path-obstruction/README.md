# A negative alternating-path contribution

The [finite-cache prefix theorem](../../../archive/prefix_2026-10-11/) already proves the extension of Coester’s injection and the factor-two miss bound. This October 11 calculation exhibits a negative component in a proposed coefficientwise proof of radial monotonicity. Run `python3 check_path.py` to recompute both rank orders directly from the two assignment weights and their derivatives.

## 1. The precise radial target

Write
$$
b=(C,C-1,\ldots,1),\qquad
Z=I(b;p),\qquad
P=\sum_{i=1}^{n}p_i,
$$
and
$$
F=PZ,\qquad G=I(b,1;p),\qquad
D=\sum_{i=1}^{n}\partial_{p_i}.
$$
The requested polynomial is
$$
\mathcal Q_{n,C}=F\,DG-G\,DF.
$$

With
$$
p_i=x_i+\cdots+x_n,
$$
we have $D=\partial_{x_n}$. For a probability vector on the ray
$$
p(\theta)=u+\theta(q-u),
$$
homogeneity gives
$$
\frac{d}{d\theta}\frac{G(p(\theta))}{F(p(\theta))}
=
-\frac{\mathcal Q_{n,C}(p(\theta))}
{n\theta F(p(\theta))^2}.
$$
Thus the conjectured coefficientwise statement
$$
\mathcal Q_{n,C}(x)\in
\mathbb Z_{\ge0}[x_1,\ldots,x_n]
\tag{P}
$$
would indeed prove ordinary radial monotonicity.

Here is an exact decomposition that distinguishes the already positive part from the difficult part.

For each item, define
$$
Z_i=\sum_{\sigma:\,i\in S(\sigma)}w(\sigma),
\qquad
w(\sigma)=\prod_{r=1}^{C}p_{\sigma_r}^{b_r},
$$
and put
$$
H=\sum_i p_iZ_i,\qquad
N_m=\sum_{i\le m}Z_i.
$$
Since $G=PZ-H$ and $\sum_iZ_i=CZ$, direct differentiation yields
$$
\boxed{
\mathcal Q_{n,C}
=
P\sum_{m=1}^{n-1}x_m
\underbrace{\bigl(N_mDZ-ZDN_m\bigr)}_{B_m}
+
Z\,T,
}
\tag{1}
$$
where
$$
T=nH-CPZ.
$$

The second term has a complete positive certificate:
$$
T=\sum_{i<j}(p_i-p_j)(Z_i-Z_j),
$$
and
$$
Z_i-Z_j
=
\sum_{r=1}^{C}
\bigl(p_i^{b_r}-p_j^{b_r}\bigr)
I\!\left(b\setminus b_r;\,p_{\widehat{i,j}}\right).
$$
Consequently,
$$
\boxed{
T=
\sum_{i<j}\sum_{r=1}^{C}
(p_i-p_j)
\bigl(p_i^{b_r}-p_j^{b_r}\bigr)
I\!\left(b\setminus b_r;\,p_{\widehat{i,j}}\right)
}
\tag{2}
$$
is coefficientwise nonnegative in the gaps.

The stronger sufficient target is therefore
$$
B_m=N_mDZ-ZDN_m
\quad\text{coefficientwise nonnegative for every }m.
\tag{3}
$$

Under the stationary law, let
$$
K_m(\sigma)=\#\bigl(S(\sigma)\cap[m]\bigr),
\qquad
V(\sigma)=\sum_{r=1}^{C}\frac{b_r}{p_{\sigma_r}}.
$$
Then
$$
\boxed{
B_m=-Z^2\operatorname{Cov}(K_m,V).
}
\tag{4}
$$
This normalized covariance is the unresolved comparison. Positivity of each $B_m$ is sufficient for $(P)$; it is stronger than what $(P)$ itself requires.

## 5. A concrete obstruction to the proposed radial proof

The natural next step is to overlay the two cache assignments appearing in $B_m$. Their union decomposes into alternating paths and cycles. Swapping the two colors on components cancels many terms.

However, **the surviving contribution of a fixed alternating path need not be positive—even after summing over its possible rank orders.**

Consider a path with endpoint popularities $x>y$, one internal popularity $z$, and the two ranks $4,1$. Summing the two rank orders gives the signed factor
$$
\begin{aligned}
\Phi(x,y,z)
={}&
3z^4(x^4y-xy^4)\\
&+
z^5\bigl(x^4-4x^3y+4xy^3-y^4\bigr).
\end{aligned}
\tag{11}
$$
At $x=2,y=1$,
$$
\Phi(2,1,z)=z^4(42-9z).
$$
Therefore
$$
\boxed{\Phi(2,1,5)=-1875.}
\tag{12}
$$

This occurs within the actual staircase problem:
$$
n=5,\qquad C=4,\qquad p=(5,4,3,2,1),\qquad m=4.
$$
Use items $4,5$ as the endpoints and item $1$ as the internal item. Put the common rank-$2$ and rank-$3$ edges on items $2,3$. Those common edges multiply (12) by
$$
4^4\,3^6>0.
$$

The two contributions underlying (12) are especially transparent:
$$
-20000+18125=-1875.
$$

This is **a negative component contribution**, not a counterexample to $B_m$ or $\mathcal Q$. It establishes that a successful injection must allow compensation between components or between different allocations of ranks to components. Preserving each path’s rank set is too restrictive.
