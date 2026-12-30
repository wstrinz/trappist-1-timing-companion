# Uniform upper bound on the reduced eigenangles

Both physical reduced returns have absolute principal eigenangles below **0.51 radians** on the entire closed mass cell. The two [recorded crossing tests](angle.json) are below 0.041461 for the 28-dimensional planar product and 0.352388 for the 14-dimensional normal product. Each test requires a value strictly below one. The inversion bound also permits energy degree 12 since $12(0.51)=6.12<2\pi$.

From this directory, replay the signed [adjoint and spectral verification](angle.py) using Python with python-flint 0.9.0. The default command recomputes both blocks and compares the rational upper bounds with the saved record.

```powershell
jobberth run --project trappist-spatial-cell --lane background --cores 1 --mem 1 --timeout 10m --label "Physical angle bound on the mass cell" -- python -B angle.py
```

The mass coordinate is $m_d/m_\star=0.000013073+10^{-8}s$ with $0\le s\le1/3$. The [v2 family certificate](../trappist-full-orbit/full-range-certificate.json) supplies the continuous E36 branch, both invariant metrics and all physical derivative enclosures on this closed cell. The [nominal spectral replay](../trappist-spatial-returns/HOMOLOGICAL.md) bounds the absolute principal eigenangles at $s=0$ by 0.49761. The argument below tests a crossing at 0.51 radians using the full physical derivatives with period and rotation held fixed during differentiation.

## A signed adjoint identity

In either ambient block write $P_k(s)$ for the degree-12 v2 panel model and $P_k+E_k$ for its exact derivative, including the nominal return rotation on the closing panel. The v2 row sums give $\|E_k\|_\infty\le e_k$. The planar bound includes additional parameter columns, which can be omitted without increasing a row sum. All norms here use complex absolute values. A real matrix has the same induced row-sum norm after complexification.

Put $\zeta=\exp(0.51i)$. If the physical fixed-time product has multiplier $\zeta$, then a nonzero solution satisfies

$$
x_{k+1}=(P_k+E_k)x_k,\qquad x_{72}=\zeta x_0.
$$

Let $K=\max_{0\le j<72}\|x_j\|_\infty$. The pinned model prefix bound $p$ and contiguous-product bound $b$ give

$$
K\le p\|x_0\|_\infty + b K\sum_{k=0}^{70} e_k
$$

by forward substitution of the errors. These input bounds hold on the larger mass interval $[-1,1]$.

Choose matrix polynomials $R_k$ of degree at most 12, set $R_{-1}=I+\zeta R_{71}$ and define $D_k=R_kP_k-R_{k-1}$. In the exact eigenvector equation the internal terms cancel, giving

$$
-x_0=\sum_{k=0}^{71}\big(D_k x_k+R_k E_k x_k\big).
$$

Consequently a sufficient condition excluding the crossing is

$$
b\sum_{k=0}^{70}e_k+
p\sum_{k=0}^{71}\left(\sup_s\|D_k\|_\infty+
 e_k\sup_s\|R_k\|_\infty\right)<1.
$$

The polynomial proposals use the signed terminal inverse multiplied by each suffix before taking norms. At 13 nodes, the terminal proposal is a dyadic midpoint of the inverse of the model product minus $\zeta I$. Successive backward products give the other 71 proposals. All entries used as interpolation data are exact dyadics. Invertibility or accuracy of the proposals is unnecessary for the identity.

## Uniform polynomial bounds

Map $[-1,1]$ to the cell by $s=(1+t)/6$. For a polynomial $B$ of degree at most $n$, in any finite-dimensional norm,

$$
\sup_{[-1,1]}\|B(t)\|
\le\sqrt{2n}\,\max_{0\le j\le n}\|B(\cos(j\pi/n))\|.
$$

Indeed, give the grid weights $1/n$ with half weight at the two ends. The Chebyshev polynomials are orthogonal for this discrete measure with squared norms 1 at degrees $0,n$ and $1/2$ at the intervening degrees, by the finite cosine sum. Evaluation at any point of the interval has squared norm at most $1+2(n-1)+1$ by Cauchy–Schwarz. Apply this scalar estimate after any unit dual functional. Use $n=12$ for $R_k$ and $n=24$ for $D_k$, including every coefficient of each product. The checker evaluates the original v2 Lagrange polynomials on the 25-node grid and extends the dyadic proposals from its even nodes to its odd nodes by interval interpolation.

## Reduction and logarithm

The planar reduced map is induced by the physical product on the invariant-level tangent space modulo the two generators. Its spectrum is included in the spectrum of the full planar product, as seen in a basis adapted to this invariant flag. The normal return restricts to the invariant subspace tangent to zero transverse angular momentum, and has the same spectral inclusion. Both products are real, so excluding $\zeta$ also excludes its conjugate. The reduced eigenvalues stay on the unit circle by the inherited positive metrics. By continuity from the nominal orbit, every physical reduced eigenangle has absolute value less than 0.51 on the whole cell. For energy degree 11 the largest argument bound in the modified-energy inversion is $11(0.51)=5.61<2\pi$.
