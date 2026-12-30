# Spatial ADM estimates at E36

Run `python -B field.py` for rounded diagnostics. The proof uses the rational results of `field.certify()`, with integer square-root enclosures. The script checks the pinned E36 chart, center, ADM kernel, nominal-domain generation sources and 72 domain receipts. It takes the E36 existence and interval integration receipts as inputs. No perturbed trajectory is assumed to stay in the nominal boxes.

The raw state is $(q,v)\in\mathbb R^{42}$ in dimensionless Euclidean coordinates. Each block contains the seven three-vectors in order. Here $q_i$ is relative to the star and $v_i$ is the archived velocity proxy. With $s=\sum_i m_i$, put $c=\sum_i m_i v_i/(1+s)$, $w_i=v_i-c$ and $w_0=-c$. The star has mass one. In the ADM kernel the time derivatives are $V_i-V_0$ and $P_i$ for $(q_i,w_i)$, hence $V_i-V_0$ and $P_i-P_0$ for $(q_i,v_i)$ by pairwise momentum balance. We use the same three-dimensional field along a planar nominal orbit and in a spatial tube. The default tube radius is $p=0.005$ about each exact orbit point at its own time.

## Derivative estimates

All operator bounds are Euclidean. For a real symmetric scalar $k$-linear form the operator norm equals the maximum absolute value on repeated unit arguments. To see this, among maximizing tuples choose one with largest norm of the sum of its vectors. Fix all except two vectors $a,b$. Unless the original norm is zero, the resulting symmetric bilinear form attains its norm on $a,b$, so its matrix sends each to the same signed multiple of the other by equality in Cauchy–Schwarz. If $a+b\ne0$ its normalized sum is an eigenvector with that magnitude. Replacing the pair with this repeated vector, choosing its common sign to align with the remaining sum, strictly increases the norm of the total sum unless $a=b$. For $a+b=0$, use two copies of $a$ with a suitable common sign. Thus a maximizing repeated tuple exists. Applying unit output functionals gives the vector-valued version.

For $r=|d|$ and unit $e$, the coefficients through order four in $1/|d+te|$ are $r^{-1-k}P_k(-d\cdot e/r)$ with

$$
P_0=1,\quad P_1=x,\quad P_2=(3x^2-1)/2,\quad
P_3=(5x^3-3x)/2,\quad P_4=(35x^4-30x^2+3)/8.
$$

Expanding the inverse square root gives these polynomials. Their values at endpoints and stationary points have magnitude at most one on $[-1,1]$. Since $d/r^3=-\nabla(1/r)$, its order-$k$ derivative has norm at most $(k+1)!/r^{k+2}$ for $k=1,2,3$.

For the 1PN increment, `pn_bounds` uses four nonnegative Taylor coefficient bounds per expression, multiplying them by convolution. For a unit raw variation the increment of a star separation has length at most one and a pair increment has length at most $\sqrt2$. Call this bound $b$. For inverse separation use $(b/r)^k/r$. For the direction vector use 1 at order zero and $2(b/r)^k$ for $k>0$ by multiplying displacement by inverse separation. Bounds on $w_i$ are $1.024+(1+\|m\|_2/(1+s))p$ at order zero, and $1+\|m\|_2/(1+s)$ at order one. The nominal domains give the starting distance floors 0.976 and 0.320, with $p$ and $\sqrt2p$ subtracted respectively.

The potential $U_i$ is majorized by one star term plus $s$ times a pair term. Write $n$ for the direction majorant and $w$ for the velocity majorant. The kernel's scalar and vector cross terms are bounded coefficientwise by $26w^2+2(nw)^2$ and $2(w+n(nw))(nw)$. The velocity numerator is bounded by $26w+2n(nw)$. The common bounds for the star's increments can be multiplied by $s$, since all its force and velocity pairs have total mass weight $s$ at star distance, and $w_0=-\sum m_iw_i$. Taking the Euclidean norm over seven velocity and seven acceleration blocks, multiplying by $(1+s)\lambda$ and by $k!$, bounds the order-$k$ raw derivative of the 1PN increment. Denote these bounds by $b_k$.

## Individual radii between knots

The nominal domain receipts give $|q_i|\le5.394$, $|w_i|\le1.024$ and the distance floors above. Every time lies within $h=1.05$ of a knot. The last knot is the rotated entrance, so its radii, speeds, radial derivatives and angular momentum lengths agree with the entrance values. At each archived knot the componentwise error is at most $10^{-12}$. The scalar bounds below use both ends of each panel and integrate for either sign of time.

Write $q_i''=-q_i/r_i^3+e_i$, $r_i=|q_i|$. For nominal lower radii $l_i$ and pair floors $d_{ij}$,

$$
|e_i|\le \sum_{j\ne i} m_j/d_{ij}^2+\sum_jm_j/l_j^2+b_0+b_1\sup\|f\|=:\epsilon_i.
$$

Indeed $q_i'=v_i+$ the position component of the 1PN increment, giving the last derivative term. A first bound for $\|f\|$ uses the uniform nominal distances and $|v_i|\le(1+s)1.024$. If $u_i$ bounds the radius, the change of $q_i\times q_i'$ from a nearest knot has norm at most $\delta=u_i h\epsilon_i$. For its initial length $L$, the displacement $z=r_i-r_i(0)$ satisfies

$$
 |z''|\le C|z|+D,\qquad C=l_i^{-3},\qquad
 D=C\left(|L^2-r_i(0)|+\delta(2L+\delta)\right)+\epsilon_i
$$

by the radial acceleration identity. Integrating twice bounds $\sup|z|$ by $(h|r_i'(0)|+h^2 D/2)/(1-h^2 C/2)$. All denominators are checked positive. The initial products use the exact knot enclosures and a $b_0$ allowance for $q_i'-v_i$. Four passes improve the nominal radii using the preceding bounds and the reverse triangle inequality. The final `star` and `pair` arrays include the spatial pad. With the default pad the seven star distances are greater than 0.99159, 1.36305, 1.91539, 2.51159, 3.30511, 4.03637 and 5.35031.

## Raw field and levels

For the Newtonian part $f_N=(v,a(q))$, the raw acceleration comprises the primary term, the direct planetary terms and the common recoil $-\sum_jm_j q_j/r_j^3$. To majorize $D^ka$, take a matrix acting on the seven position-block lengths of the first unit direction. In row $i$ add the primary coefficient $1/r_i^{k+2}$ on the diagonal and the recoil coefficients $m_j/r_j^{k+2}$ in column $j$. Each pair adds $m_j(\sqrt2)^{k-1}/d_{ij}^{k+2}$ in columns $i,j$ because the other $k-1$ input differences have lengths at most $\sqrt2$. Multiply by $(k+1)!$. The square root of the product of maximum absolute row and column sums bounds this operator by $A_k$.

Consequently $\|Df\|\le \max(1,A_1)+b_1$ and $\|D^kf\|\le A_k+b_k$ for $k=2,3$. The symmetric part of $Df_N$ has off-diagonal blocks $(I+Da)/2$ and its transpose. Its norm is at most $(1+A_1)/2$, so the logarithmic norm in either time direction is bounded by $(1+A_1)/2+b_1$. This controls travel between a point and a nearby knot on either side.

Put $G=(\mathrm{diag}(m)-mm^T/(1+s))\otimes I_3$. In canonical relative coordinates the momenta are $Gv$. Therefore $\nabla H=(-G f_v,G f_q)$ and $J=\sum_i q_i\times(Gv)_i$. The matrix $G$ is positive with norm at most $m_{\max}$. Thus $\|D^2H\|\le m_{\max}\|Df\|$. The two mixed terms of $D^2J$ have total vector norm at most $m_{\max}$ by Cauchy–Schwarz on the two input blocks. For the combined four levels the second derivative bound is $m_{\max}\sqrt{1+\|Df\|^2}$ and the third is $m_{\max}\|D^2f\|$. These derivatives cover spatial variations at every point in the pad.

## Signed endpoint correction

The map is $C(a)\phi_t(x)$ on the already derotated endpoint, with $C$ the clockwise axial rotation. Each of $\|x-x_*\|,|t|,|a|$ can be as large as $\tau=10^{-6}$. The inequality $\tau(1+F)<p$ for the field cap $F$ keeps the entire signed-time slab within the entrance pad by first exit. Write $L,B,D$ for first through third field derivative bounds and $R$ for the state cap. The first three fixed-time flow variations have bounds

$$
E=(1-\tau L)^{-1},\qquad V=\tau B E^3,\qquad W=\tau E(DE^3+3BVE)
$$

by variation of constants and $e^{\tau L}\le E$. The time derivative of the flow is $f$ evaluated at the endpoint, including at negative times. Each angular derivative of the rotation has norm at most one. In argument order $x,t,a$, the following matrix bounds the Hessian blocks,

$$
\begin{pmatrix} V&LE&E\\ LE&LF&F\\ E&F&R \end{pmatrix}.
$$

The third derivative blocks in order $xxx,xxt,xxa,xtt,xta,xaa,ttt,tta,taa,aaa$ are bounded by

$$
 W,\ BE^2+LV,\ V,\ (BF+L^2)E,\ LE,\ E,\ BF^2+L^2F,\ LF,\ F,\ R .
$$

The maximum row sum in the symmetric matrix and the Frobenius norm over all ordered triples give joint Euclidean bounds. The signs enter through the actual event generators at zero adjustment. These inequalities control the nonlinear errors for both signs. With the default pad the field, first derivative, two-sided logarithmic norm, Hessian and third derivative bounds are below 2.976, 2.056, 1.528, 6.254 and 25.772. The joint event Hessian and third derivative bounds are below 12.793 and 80.89.
