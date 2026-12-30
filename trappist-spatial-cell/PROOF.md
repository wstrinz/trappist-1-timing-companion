# Uniform nonlinear return and the first possible exit

Fix any one real mass in $0\le s\le1/3$. Keep this same mass for the whole orbit. All constants below apply to every such choice. The [geometry](SECTION.md), [complex field](CELL-FIELD.md), [angle exclusions](ANGLE.md) and [moving metric](FRAMES.md) are inputs to [replay.py](replay.py). The [record](cell.json) stores exact rational upper bounds. We use $G$ for the positive form on the 36-dimensional section at this mass, with scale $10^{11}$ on both blocks. All ambient norms and the norm on the pair of signed corrections are Euclidean. Their complex extensions are Hermitian.

## Lift and analytic return

Put $e=\|I:G\to2\|_{\rm upper}$, $g=\|I:2\to G\|_{\rm upper}$, $j=\|D^+\|_{\rm upper}$ and $\ell=jH_2$, with $H_2$ the joint Hessian bound for the four levels. For a trial $G$ disk $R_i$ choose $v>e+R_i\ell v^2/2$, $\ell vR_i<1$. For input length $\sigma\le R_i$, the [level equation](SECTION.md) is a contraction on corrections of size $d\sigma^2$, $d=\ell v^2/2$. The lifted displacement has length at most $v\sigma$. This works for complex input on each line of real unit direction, including the limiting value at zero. Two lifts of the same displacement inside the full $p=10^{-5}$ tube coincide by $\ell p<1$.

Let $D_*$ bound any internal signed segment, $U$ the $G$-to-ambient signed prefixes and $W$ the ambient-to-$G$ projected suffixes. Let $B_0,B_1,B_2$ bound $N^+$, the signed linear event response from a unit $G$ input, and the suffixes ending in $N^+$, respectively. These are computed before taking the maximum over knots. The two-sided logarithmic norm bound $\lambda$ on real reference trajectories gives
$$
 E(t)=\exp(\lambda|t-t_i|),\quad t_i\ \text{a nearest knot},\qquad
 I=144\frac{\exp(3\lambda h)-1}{3\lambda},\quad h=1.05 .
$$
The sum of the integrals of $E^3$ over the 144 half panels is at most $I$. The closing derotation is absorbed in the last knot. It is an isometry. Transitions from an arbitrary earlier time $t'$ to $t$ are bounded by $E(t)D_*E(t')$ by propagating through nearest knots. This includes using either sign of the short propagation when two times are in the same cell.

For the field Hessian cap $H_f$ choose
$$
 Q=d+H_f I Z^2/2,\qquad Z>U+R_i D_* Q,\qquad
 R_i Z\exp(\lambda h)<p .
$$
Duhamel's formula applied up to a first possible exit bounds the displacement at $t$ by $\sigma E(t)Z$. The forcing has two factors of $E$ from the displacement and one from transport back to the nearest knot. The initial lift correction costs $d\sigma^2$. The strict tests preclude a first exit and give holomorphic existence through all 72 panels on the entire trial disk. At the last knot the displacement is bounded by $\sigma Z$.

For the joint time and angle variable take $\|w\|\le w_*\sigma$, $H_c$ the event Hessian cap and $S=H_c(Z^2+w_*^2)/2$. The fixed point for the signed correction maps its ball strictly inside itself by
$$
 w_*>B_1+R_i(B_2Q+B_0 S).
$$
The joint input size is at most $R_i\sqrt{Z^2+w_*^2}<10^{-6}$, and the Lipschitz constant is bounded by $B_0 H_c$ times this size, strictly below one. The corrected displacement is the orthogonal projection away from the two generators of the fixed-time endpoint plus the short nonlinear remainder. Its full length is bounded by $\sigma(Z+R_i S)$, checked inside $p$. The horizontal return $F$ therefore satisfies
$$
 \|F(u)-Au\|_G\le\beta_i\sigma^2,\qquad \beta_i=WQ+gS.
$$
These estimates use the full complex line disk. The real section map near zero is symplectic for the pulled-back form as in [the nominal derivation](../trappist-spatial-returns/HOMOLOGICAL.md). Analytic uniqueness near zero makes the Taylor germ identical across the trial disks.

## Form variation and the logarithm

On $R_\omega=10^{-6}$ use the lift comparison alone. Differentiating the level equation gives a bound $\Delta=e\,q/(1-q)$ on the correction to the lift derivative, with $q=\ell R_\omega v<1$. Thus the pullback variation in the $G$ norm is at most $10^{11}m_{\max}\Delta(2e+\Delta)$. This is evaluated on the larger chart separately from the trajectory argument.

The [degree-11 modified energy argument](../trappist-spatial-returns/MODIFIED.md) applies with the following changes of constants, all verified uniformly here.
$$
 0.0200904670\le|\theta|<0.51,\qquad
 \|\Omega\|_G\le 1/0.0200904670,\qquad
 \|\log A\|_G\le0.51 .
$$
The existing generator is loaded with this pair of angle bounds and with its inverse-average cache cleared. For each $2\le k\le10$ the logarithm uses the inverse of a time average, bounded in operator norm by $x_k/\sin x_k$, $x_k=(k+1)0.51/2$. Its largest bound is below 8.493. The corresponding calculation on two-forms uses at most 11 slots too. The inequality $11(0.51)=5.61<2\pi$ excludes the first nonzero pole. Zero combinations have a removable value equal to 1. No division by a three-multiplier gap is involved, and no nominal triple-gap estimate is extrapolated.

Write $R=2\,10^{-9}$ for the largest certified analytic return disk. For the scaled map $F(Rx)/R$ use coefficient bounds
$$
 f_1=1,\qquad f_k=\min_i\beta_i R (R/R_i)^{k-2},\quad 2\le k\le11,\qquad
 \tau=\beta_R R
$$
where $\tau$ controls all higher coefficients. The bounds follow by Cauchy on each line, then real Hilbert-space polarization of symmetric Taylor coefficients. The form coefficients use the variation above times $(R/R_\omega)^k$. The finite logarithm matches the map through degree 10. Its contraction with the pullback form gives a polynomial energy with leading term $\|x\|_G^2$ and drift zero through degree 11. Only coefficient upper bounds $p_k$ are needed. The common scale and the inverse-average test are important for this spatial statement.

## Outgoing image and finite induction

Let $r<R$ be the trial outer radius in $G$. Before using the energy induction, bound **every tentative image** by
$$
 g_*(t)=\sum_{k=1}^{11} f_k t^k + \tau t^{12}/(1-t),\qquad
 r_+=\min\big\{ Rg_*(r/R),\ \min_{R_i\ge r}r(1+\beta_i r)\big\}.
$$
The replay requires $r_+<R$ and verifies the lift at $r_+$. Both the actual endpoint and this reconstructed lift for the projected output lie inside $p$. They have the same free displacement, levels and section, so lift uniqueness identifies them. This check applies even on the step that would leave $r$.

| Quantity | 1,000 | 1,000,000 |
|---|---:|---:|
| $r$ used, exact | $3.3620079014177\,10^{-11}$ | $2.7773421033998\,10^{-11}$ |
| $r_+$ upper | $3.41880\,10^{-11}$ | $2.81610\,10^{-11}$ |
| Full tentative endpoint upper | $2.73859\,10^{-11}$ | $2.26234\,10^{-11}$ |
| Reconstructed lift upper at $r_+$ | $2.76157\,10^{-11}$ | $2.27474\,10^{-11}$ |
| Distortion at $r_+$ upper | 0.651907 | 0.532881 |
| Joint signed correction upper | $1.35133\,10^{-13}$ | $1.11633\,10^{-13}$ |

Set $\delta(x)=\sum_{k=3}^{11}p_k(x/R)^{k-2}$ and $H=r^2(1-\delta(r_+))>0$. A tentative image with energy below $H$ must be inside $r$. For input length $\sigma\le r$ its drift is bounded by $(\sigma/r)^{12}D(r)$, where
$$
 D(r)=R^2\left[\sum_{k=2}^{11}p_k\,g_*(t)^k\right]_{>11}\bigg|_{t=r/R}.
$$
Here the brackets keep powers above 11. For normalized energy $y=E/H$ we have $\sigma^2/r^2\le y$, so $y_{\rm next}\le y+(D(r)/H)y^6$. The inverse fifth power decreases by at most $5D(r)/H$ by convexity. Zero energy occurs only at the center inside the comparison disk. For $N$ returns and initial $G$ bound $s_0$ it suffices to check
$$
 \left(\frac{s_0^2(1+\delta(s_0))}{H}\right)^{10}
 \left(1+5ND(r)/H\right)^2<1.
$$
The independent [rational verifier](audit_cell.py) checks the disk inclusions and recomputes this inequality with a separate scalar flow expansion, sine lower estimates and direct subtraction of the finite polynomial prefix. Each flight takes $T(s)+\tau$ with $T(s)>150$ and signed correction $\tau$ bounded in the table. Equivariance permits the successive rotations to accumulate along a single physical trajectory.

