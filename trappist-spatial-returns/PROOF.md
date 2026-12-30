# Spatial return proof at the exact E36 center

## Reference and section

The reference is the exact planar relative periodic solution inside the E36 shooting enclosure. The numerical center has SHA-256 `af98790c623e92026ed0b5e61f9269d6d14a6026e8b4141b3889b2b5e27aa5a9`. We use the same nominal masses, ADM coefficient, fixed closing rotation, levels and dimensionless units as the planar finite-nudge candidate. The pinned [tightening](../trappist-full-orbit/tight-nominal-root.json) bounds the component and period errors about the refined predictor by $1.205\,10^{-23}$, with the three archived entrance anchors supplied exactly. Every component is checked inside its E36 regional domain. The 72 reference intervals each last $T/72$ for the exact period $T$.

Positions are relative to the star. The other variables are the archived relative velocity proxies. In the planar block the order is seven position pairs followed by seven proxy pairs, and the vertical block uses the corresponding 14 third components. Reordering these into 42 spatial components is a Euclidean isometry. Write $\Omega_a$ for the ambient form with positive upper right mass block $M=(\operatorname{diag}m-mm^T/(1+\sum m_i))\otimes I_3$. The spatial field, levels, tube and derivatives are justified in [FIELD.md](FIELD.md) and [COMPLEX-FIELD.md](COMPLEX-FIELD.md).

Fix $(H,-J_z,J_x,J_y)$ to the values at the exact entrance $x_*$. Denote their differential there by $D$. For the time and clockwise axial generators $N=[f(x_*),Jx_*]$, the planar rows are $N^T\Omega_a$. The two infinitesimal tilts have vertical columns $(y,-x)$ at each pair, including proxies. Calling this matrix $B$, the other two rows are $B^T\Omega_a$. Their product with $B$ is skew with upper right entry $J_z>0$. Thus the tilt plane is transverse to the allowed vertical space. Once the angular-momentum vector is fixed, its rotational stabilizer is axial. The two remaining generators are independent and tangent to the levels.

The free space is $U=\ker D\cap\ker N^T$, with 24 planar and 12 vertical dimensions. Use any Euclidean orthonormal basis of $U$, or work with its ambient vectors as the code does. The orthogonal projector is $P=I-D^+D-NN^+$, with Moore–Penrose inverses. After removing the tilt plane symplectically, the restricted form on the planar level tangent has radical exactly the two generators. Its restriction to the horizontal representative, together with the vertical symplectic complement, is therefore nondegenerate. The [independent check](INDEPENDENT.md) uses a different pivot construction.

Write $u\in U$ for the free displacement and $\lambda$ for the four levels. Solve for $z\in\operatorname{im}D^T$ by
$$
z=-D^+\big[\lambda(x_*+u+z)-\lambda(x_*)-D(u+z)\big].
$$
The lifted section point is $\ell(u)=x_*+u+z$. For a proof norm input of length $s\le r$ with $\|u\|_2\le e s$, take a strict upper solution $v>e+r\|D^+\|H_2v^2/2$, where $H_2$ bounds the joint level Hessian. The normal correction is at most $D_0 s^2$ with $D_0=\|D^+\|H_2v^2/2$. This is a contraction on that correction ball. Any two solutions with the same free displacement and full displacements at most $\rho$ agree by $\|D^+\|H_2\rho<1$. The final return disks use $\rho=10^{-5}$. The separate form calculation uses $\rho=10^{-4}$ on the level chart alone. The lift is holomorphic by uniform local contraction.

## The corrected event

Integrate all 72 panels for time $T$, including the reference derotation in panel 71. Write $y$ for this endpoint displacement about $x_*$. Apply an additional signed time $t$ and clockwise angle $a$ there. Autonomy and axial equivariance give the same result as time $T+t$ and the combined rotation. For $w=(t,a)$ write the new displacement as
$$
y+Nw+R(y,w),\qquad w=-N^+(y+R(y,w)).
$$
This fixes $N^T$ times the endpoint displacement to zero. Both signs of $t$ are included. On the real leaf axial rotation preserves the full angular momentum vector because its transverse components vanish. Thus the corrected map in free coordinates is $F(u)=P(y+R)$ and the full displacement is $(I-NN^+)(y+R)$. If $\|F(u)\|_G$ is inside the incoming ball, the larger uniqueness domain for the lift identifies this endpoint with $\ell(F(u))$. Rotations can be accumulated, so iterating this local event constructs successive returns along the same trajectory. No first-crossing convention is needed.

Write $y=s y_1+O(s^2)$ on a ray. The verifier bounds $\|y\|_2\le bs$ and $\|N^+ y_1\|\le a_0$ using signed matrices. If $\|w\|\le ws$ with the letter $w$ also denoting the scalar bound, then $\|R\|\le s^2 S(w)$. The refined bound is
$$
S(w)=H_{xx}b^2/2+\|(H_{xt},H_{xa})\|_2 b w + H_{\rm event} w^2/2.
$$
Here the $H$ entries are the joint derivative bounds of the short event. On a disk where the fixed-time nonlinear error is at most $c s^2$, require $a_0+r\|N^+\|(c+S(w))<w$ and $r\|N^+\|H_{\rm event}\sqrt{b^2+w^2}<1$. The replay checks the domain and $r(b+r S(w))<\rho$. This yields one analytic branch near zero, including complex scalars on each real input line. For the spatial orbit the time and angle are real. Positivity of the flight time follows from $T>150$.

## Invariant linear metric

Let $A=DF(0)$, the horizontal projection of the derotated derivative restricted to $U$. The corrected return preserves the pullback form as shown in [HOMOLOGICAL.md](HOMOLOGICAL.md). Use one common scale $c=10^{11}$ on both blocks. With $\Omega=c\Omega_a|_U$, let $K=\Omega A-A^T\Omega$ and $G=\Omega\log A$. The eigenangle and congruence tests imply $0<K/2\le G\le1.0426 K/2$ and $A^TGA=G$.

[metric.py](metric.py) evaluates the planar congruence in the E38 complex proposal $V$ using its certified componentwise bound $|V^{-1}A_{\rm pivot}V-D_\lambda|\le E$. Here $D_\lambda$ is diagonal. The oblique lift $K_0$ with pivot rows 15 and 17 is reconstructed at the tightened exact center. Orthogonal projection of $K_0$ into $U$ changes its columns by generators, preserving the reduced form. For $H=V^*K_0^T\Omega_a K_0 V$, the Hermitian part of $H D_\lambda$ has error bounded entrywise by the symmetric part of $|H|E$. Divide by the positive diagonal midpoint scales on both sides. The maximum absolute row sum bounds the normalized defect $\epsilon$. Conjugate pairs give the real columns $\Re V,\Im V$ with the factor $\sqrt2$ in the code. In the vertical block an interval matrix from E42 is normalized by congruence with a proposed Cholesky inverse, and the resulting identity defect is checked. Each real frame $S$ satisfies
$$
(1-\epsilon)I\le S^T(K/2)S\le(1+\epsilon)I.
$$
The forward unit-ball enclosure uses $S/\sqrt{1-\epsilon}$, the output operator uses $\sqrt{1.0426(1+\epsilon)}\,S^+P$. Denote these by $U_0,W$. Thus $\|u\|_2\le e\|u\|_G$ and $\|u\|_G\le g\|u\|_2$ from their largest block norms. The auxiliary frames overbound unit balls, and the exact invariant norm is used in the iteration.

## Signed transitions

[spatial.py](spatial.py) reads 2,016 hash-pinned planar columns, including the three E37 entrance columns. In each vertical block it reads 12 physical input columns and completes the two missing directions by the exact action on tilts. At the last panel their axes rotate by the archived clockwise matrix. The second implementation reconstructs the full vertical transfer from the archived quotient and tilt data.

For panel matrices $A_i=M_i+E_i$ with midpoint $M_i$ and $\|E_i\|\le e_i$, let $B_{ji}$ bound the signed midpoint product from $i$ to $j$. [transport.py](transport.py) uses high-precision prefix products and enclosed inverses. The estimate
$$
D_{ji}=B_{ji}+\sum_{i\le k<j} B_{j,k+1} e_k D_{ki}
$$
bounds the exact transition by induction. The analogues with input $U_0$ or terminal factor $W$ or $N^+$ multiply signed matrices before taking norms. A Gram row sum bounds spectral norm. For the sharpened estimate the symmetric midpoint of the Gram matrix is raised to power 16, its spectral radius bounded by a row sum to the power $1/16$, and the Gram perturbation added before taking the square root. All segment calculations use the physical Euclidean norm.

Let $X(t,s)$ denote the exact nominal propagator with the rotation absorbed at the terminal knot. Partition time by nearest knot, giving 73 cells. For $t$ in cell $i$ put $E_t=\exp(L|t-t_i|)$ using the two-sided nominal logarithmic norm cap $L$. Then $\|X(t,s)\|\le E_tD_{ij}E_s$ for $s$ in cell $j\le i$. The estimate applies when traversing a partial cell in either direction. It includes the terminal rotation, which is a block isometry. First-exit arguments integrate positive bounds over whole cells even when only part of a cell has elapsed.

The [initial checkpoint](energy-checkpoint.json) first bounds the ambient displacement by $s E_t Z_i$. With $a_i$ the transported linear bound and $B_f$ the complex field Hessian bound, the scalar check is
$$
Z_i>a_i+rD_{i0}D_0 + \tfrac12 r B_f\sum_{j\le i}D_{ij} Z_j^2\int_j E_\sigma^3\,d\sigma .
$$
At entry to a new cell use the already verified earlier cells. Until a first exit the same cell contributes at most its proposed integral, excluding exit by strict inequality. At the terminal knot the projected version uses the signed output gains. This is the Galilean signed-segment argument adapted to the spatial ADM field.

## Controlling the nonlinear terms

The [rotation comparison](ROTATIONS.md) gives the sharper propagated corrections and bounds on analytic disks. For $s=\|u\|_G$, the full return on each disk satisfies $\|F(u)-Au\|_G\le\beta s^2$. The elementary estimate $s_{k+1}\le s_k+\beta s_k^2$ gives $s_k^{-1}\ge s_0^{-1}-k\beta$ until exit. The checkpoint includes that test as well as the corrected energies.

For the scaled section form $\omega_u=c(D\ell_u)^T\Omega_aD\ell_u$, differentiation of the lift gives $\|D\ell_u-D\ell_0\|\le e\,b/(1-b)$ on a form disk of radius $r_\omega$, where $b=\|D^+\|H_2 v r_\omega$. With this derivative difference bounded by $d$, the form variation is at most $c m_{\max}d(2e+d)$. A separate estimate of $D\omega_0$ uses the restricted level Hessians. The [corrected energy argument](MODIFIED.md) constructs finite polynomials without evaluating high-order return tensors, bounds their distortion and their one-step drift, and checks the barrier throughout each requested number of iterates. Each outward-rounded free outer radius uses the same Euclidean convention as its starting radius.
