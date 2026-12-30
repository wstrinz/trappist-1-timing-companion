# From signed variations to a tube at every time

Fix an arbitrary real mass in the [eight-cell cover](SECTION.md) for the entire trajectory. Write $x_*$ for its exact entrance, $T$ for its period, $C$ for clockwise axial rotation and $\Theta$ for the fixed closing angle at this mass. Thus $C(\Theta)\phi_T(x_*)=x_*$. The chart uses the fixed $H,J_x,J_y,J_z$ levels and all 36 free coordinates. Use the [moving invariant norm](FRAMES.md) at this mass throughout the argument. The calculations below are uniform and require no variation of mass along a trajectory.

## Analytic lift, reference and event

Let $e,g$ be the respective bounds from $G$ to ambient Euclidean norm and from Euclidean horizontal norm to $G$. Put $\ell=\|D^+\|H_2$ using the joint level Hessian bound of [FIELD.md](FIELD.md). For every trial $G$ disk of radius $R$ take $v>e+R\ell v^2/2$ with $\ell Rv<1$. The level equation contracts on corrections of size $d\sigma^2$ where $d=\ell v^2/2$ and $\sigma\le R$ is the input norm. The lifted displacement is at most $v\sigma$. Uniqueness holds among displacements inside the $p=10^{-5}$ ambient tube since $\ell p<1$. This applies also to complex scalar multiples of real unit directions.

Divide the reference flight into 72 equal panels. Each time lies within $h=1.05$ of a nearest knot. The two end knots have one half panel each, the others two. Let $E_t=\exp(\lambda|t-t_j|)$ in the nearest-knot region of $j$ with $\lambda$ the two-sided logarithmic norm cap. For a transition from region $i$ to region $j$ the bound is $E_t D_{ji}E_{t'}$ from the signed knot products. This is valid even when short propagations run backwards from a knot. For output projection one uses the signed projected suffix directly. The derotation in the last panel is an isometry.

Write $y$ for displacement after nominal time $T$ and derotation. For $w=(t,a)$ apply the short signed time and angle event at that endpoint. The new displacement and the fixed-point equation are
$$
 y+Nw+\mathcal R(y,w),\qquad w=-N^+(y+\mathcal R(y,w)).
$$
For $\|y\|\le z\sigma$, $\|w\|\le b\sigma$ the remainder costs at most $\sigma^2 S$, where
$$
 S=H_{xx}z^2/2+\|(H_{xt},H_{xa})\|_2zb+H_c b^2/2 .
$$
Here $H_c$ and the individual blocks are the [event Hessian caps](FIELD.md). The tests require $R\sqrt{z^2+b^2}<10^{-6}$ and $\|N^+\|H_cR\sqrt{z^2+b^2}<1$. The event inclusion uses the signed linear bound $b_1$ on $N^+X$ from a unit $G$ ball, plus a bound on the nonlinear terminal displacement. After projection away from $N$, the full endpoint is within $(z+RS)\sigma$. It is checked inside $p$. The lift and event are unique analytic germs on all the trial disks.

## Three estimates of the nonlinear return

1. The first comparison in [range_energy.py](range_energy.py) uses the global field Hessian $H_f$ and the maximum signed segment bound $D_*$. With $U$ the largest signed prefix on the $G$ unit ball, it verifies
$$
 Z>U+R D_*\left(d+\tfrac12 H_f Z^2\,144\frac{\exp(3\lambda h)-1}{3\lambda}\right).
$$
Before a first exit, $\sigma E_t Z$ bounds displacement. Duhamel gives two exponential factors from the quadratic force and one from transport to a knot, excluding exit by strict inequality. Projection and the short correction then follow [the single-cell argument](../trappist-spatial-cell/PROOF.md) with the new constants.

2. [range_body.py](range_body.py) compares the linear variation $l$ and a transported output functional with individual Kepler rotations. The full variational field is the independent Kepler field $f_K$ plus a perturbation $f_P$ here including both the Newtonian coupling and the 1PN increment. At a knot let $c_i,e_i$ bound the fitted rotation coefficient and the residual of body $i$. Include the full vertical residual by orthogonality. They remain bounded on the half panel by comparison with the primary variational equation. Its two-sided logarithmic norm is bounded by $L_i=(1+2/r_i^3)/2$ where $r_i$ is the stellar distance floor. If $s_i$ bounds body state length, $\epsilon_i$ the perturbing field and $H_{ik}$ its block derivatives, a residual upper solution $u_i$ must exceed
$$
 \exp(L_i h)e_i+\frac{\exp(L_i h)-1}{L_i}
 \left(c_i\epsilon_i+\sum_k H_{ik}(s_kc_k+u_k)\right).
$$
The adjoint uses the transposed coupling matrix. The bounds follow by differentiating the rotation fits, which solve the primary equations exactly along a Kepler solution. Each $H_{ik}$ includes recoil $2m_k/r_k^3$, the 1PN Jacobian cap and the direct pair contributions $2m_k/r_{ik}^3$ to both input columns of the pair in row $i$. The stellar floors, pair floors and caps are uniform in mass.

Subdivide each half panel into 16 parts. Evaluate each increasing exponential comparison at the far edge. The primary acceleration Hessian on pure tangential displacement is radial, and pairs to zero with tangential adjoint velocity. In the projected bound remove just that product from the expanded nonnegative estimates. All residual, mutual, recoil, complex-offset and 1PN contributions remain. The complex excess coefficient comes from the actual Hessian difference bounded in [FIELD.md](FIELD.md). For post-linear displacement $\le\sigma^2 E_t c_j$, the integrated raw and projected bounds divided by $\sigma^2$ are quadratic polynomials $b_j(Rc_j),p_j(Rc_j)$ with nonnegative coefficients. Raw bounds include the additional transport factor to the nearest knot. Check
$$
 c_j>D_{j0}d+\sum_{i<j}D_{ji}b_i(Rc_i)+b_j(Rc_j).
$$
These strict triangular inequalities include a possible exit partway through the current region. The projected nonlinear coefficient is bounded by the transported lift, $\sum p_i(Rc_i)$ and $gS$.

3. [range_rotation.py](range_rotation.py) uses a second-order identity to improve the estimates further. Fix a real unit input and a complex multiplier $\zeta$ of modulus $\sigma$. In each nearest-knot region let $M$ be the block diagonal matrix of the fitted clockwise rotations of the linear solution. Its coefficients are constant in time in this region. With $x$ the reference, put $l_0=l-Mx$ and $B=Ml-M^2x/2$. Differentiating Kepler rotational equivariance gives
$$
 \tfrac12 D^2 f[l,l]-(\partial_t-Df)B
 =\tfrac12 D^2 f_K[l_0,l_0]+\tfrac12 D^2 f_P[l,l]
 -(M Df_P-Df_P M)l+\tfrac12(M^2f_P-Df_P M^2x).
$$
At a region change the jump is $(M_+-M_-)(l_{0,+}+l_{0,-})/2$. In body $i$ its norm is at most $(u_{i,+}+u_{i,-})^2/(2r_i)$, using the common position to bound the difference of the two rotation coefficients. The same identity holds in the final rotated frame. We include both endpoint terms, jumps and the forcing on the right. The [rotation derivation](../trappist-spatial-returns/ROTATIONS.md) details the component bounds. The interval chart at the entrance, the projected polynomial frames and the physical metric defects bound the level Hessians on a real $G$ unit input. The transverse pair uses its mixed planar and vertical blocks. This bounds both the quadratic lift and the first derivative of the pulled-back form. The pure endpoint Hessian of the short correction vanishes at zero time and angle. The resulting real quadratic coefficient of the return is below 85,282.

For the complex displacement $\delta$ set $\eta=(\delta-\zeta l)/\zeta^2-B$. Use the removable value at zero. The extra forcing in its equation is bounded by
$$
 R M_2 b+\tfrac12 H_f R^2 b^2+H_3 R (u+Rb)^3,\qquad
 b=\|B\|_{\rm upper}+E_t c_j,\quad u\ge\|l\|.
$$
$M_2$ is the mixed field Hessian with the first input along $l$. The Newtonian Hessian difference from [FIELD.md](FIELD.md) is linear in the displacement, so the cubic coefficient costs at most its recorded change divided by $6p$. The 1PN tail costs at most $M_{PN}/(\rho^3(1-p/\rho))$ by Cauchy on the disk $\rho=0.05$ with field increment cap $M_{PN}$. Their sum bounds $H_3$.

Integrate the nonnegative powers of $E_t$ by $(\exp(k\lambda h)-1)/(k\lambda)$ per half panel, using $h$ at $k=0$. Let $F_i(c_i)$ include the raw quadratic forcing and this excess, with the additional $E_t$ to transport to the knot and the incoming jump cost. The strict comparison
$$
 c_j>D_{j0}(d+\|B(0)\|_{\rm upper})+\sum_{i<j}D_{ji}F_i(c_i)+F_j(c_j)
$$
bounds $\|\eta\|$ by $E_t c_j$ by first exit. Consequently every point of region $j$ is within
$$
 \sigma P_j,\qquad P_j=u_j+R(\|B_j\|_{\rm upper}+e^{\lambda h}c_j)
$$
of the same-time reference in the local frame. The script checks this inside $p$. At the final knot use $E_T=1$ and the signed prefix to obtain the pre-event coefficient $z$. Check $b>b_1+R\|N^+\|(\|B_{72}\|_{\rm upper}+c_{72}+S)$. The fixed-time projection uses the adjoint directly with no additional exponential from transport to a knot.

## Degree-11 energy and outgoing chart

Use the [finite-logarithm theorem and arithmetic](../trappist-spatial-returns/MODIFIED.md) with this range's verified bounds $0.0200058352\le|\theta|<0.51$ and common scale $10^{11}$. The largest generator norm for the vector and form averages is $11(0.51)=5.61<2\pi$. The largest inverse bound $x/\sin x$ at half that argument is below 8.493. The exact zero combination has limiting factor 1. No three-frequency gap is assumed.

The normalized return uses analytic radius $R_*=10^{-6}$. Each disk supplies bounds on the map minus its linear part. For degrees at least three the explicit rotation terms above are quadratic and drop out. The remaining terms are the transported lift, integrated excess and short event. Take the best Cauchy coefficient bound separately for each contribution, add, and take the minimum with the whole-map estimate. On disks reaching $R_*$ the same argument bounds the infinite tail from degree 12. Linewise bounds imply multilinear estimates by Hilbert-space polarization. The form variation on its own chart of radius $R_\omega=4\,10^{-6}$ uses $\Delta=e q/(1-q)$ with $q=\ell v R_\omega<1$, giving $10^{11}m_{\max}\Delta(2e+\Delta)$. The better direct first derivative is used when smaller.

The time-one germ of the finite logarithm matches the map through degree 10. The energy with quadratic leading term has drift zero through degree 11. As in the cited derivation write $\delta_E(r)$ for the fractional energy distortion, $D_E(r)$ for the absolute drift from the positive tail and $g_*$ for the scaled scalar map bound. Before invoking confinement, every trial image of $\|u\|_G\le r$ has norm bounded by
$$
 r_+=\min\{R_*g_*(r/R_*),\ \min_{R_i\ge r}r(1+\beta_i r)\}.
$$
The replay checks $r_+<R_*$, and checks the chart again at $r_+$. In the million-return row, $r=9.25\,10^{-8}$ and $r_+<9.334\,10^{-8}$. The full corrected displacement and the lift reconstructed from its projection are each below $7.60\,10^{-8}$, inside the $10^{-5}$ uniqueness tube. Thus even a hypothetical exiting iterate lies in the chart.

Let $H_*=r^2(1-\delta_E(r_+))>0$. The normalized energy $y=E/H_*$ dominates $\|u\|_G^2/r^2$ up to $r_+$. The degree-12 drift tail implies $y_{\rm next}\le y+(D_E(r)/H_*)y^6$ for inputs in $r$. Convexity bounds the decrease in the inverse fifth power by $5D_E(r)/H_*$. The center is fixed. Hence for starting norm $s_0$ the uniform test is
$$
 \left(\frac{s_0^2(1+\delta_E(s_0))}{H_*}\right)^{10}
 \left(1+5N D_E(r)/H_*\right)^2<1 .
$$
It implies the next energy is always below the barrier, including on a tentative exit step. The [rational audit](audit_range.py) checks these estimates with a separate scalar flow expansion and polynomial prefix subtraction.

## Continuous alignment through all flights

For each step $j$ let $t_j,a_j$ be the signed time and rotation corrections, with $\sqrt{t_j^2+a_j^2}\le w=rb$, and set $\Delta_j=T+t_j>0$. Let $\tau_j$ be elapsed physical time before flight $j$, and $A_j$ the cumulative clockwise rotation used to bring the physical state to the chart. Thus $\tau_0=A_0=0$, $\tau_{j+1}=\tau_j+\Delta_j$ and $A_{j+1}=A_j+\Theta+a_j$.

For $0\le u\le\min(T,\Delta_j)$ the piecewise bound above gives $\|C(A_j)x(\tau_j+u)-\phi_u(x_*)\|\le r\max_i P_i$. A negative $t_j$ simply shortens the flight. If $t_j>0$, compare the two flows past $T$ in their common derotated frame. The reference is again the entrance, and the difference starts at most $rz$. The logarithmic norm bound gives at most $rz/(1-\lambda w)$, which is strictly inside the field tube and excludes first exit on the extension. Write $R_0$ for the maximum of these two bounds. This already bounds distance to the orbit modulo phase and axial rotation.

One can make the alignment **continuous** across every event. For $\sigma=u/\Delta_j$ on this flight take the comparison curve
$$
 y(\tau_j+u)=C(-A_j-\sigma a_j)\phi_{u-\sigma t_j}(x_*).
$$
The local reference phase runs monotonically from 0 to $T$. Its end is $C(-A_{j+1})x_*$, the start of the next comparison arc. Equivalently use global phase $jT+\sigma T$ and axial angle $-A_j+j\Theta-\sigma a_j$, both continuous when unwrapped. Time interpolation costs at most $F|t_j|$, and angle interpolation costs at most $S_x|a_j|$ for the reference field and state bounds from the field proof. Consequently
$$
 \|x(t)-y(t)\|_2\le R_0+\sqrt{F^2+S_x^2}\,w,\qquad 0\le t\le\tau_N .
$$
The reference has the same field and state bounds on all arcs by axial equivariance. No factor of $N$ multiplies the alignment cost. All earlier rotations have already been incorporated in $A_j$. For one million returns $R_0<8.674\,10^{-8}$ and the interpolation cost is below $3.344\,10^{-9}$, so $9.1\,10^{-8}$ is sufficient. These are finite orbit-distance bounds. They do not bound the accumulated phase error at a fixed clock time without allowing phase and axial alignment.

