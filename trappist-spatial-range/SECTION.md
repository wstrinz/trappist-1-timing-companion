# Spatial section across the full mass range

For $-1\le s\le1$ let $m_d/m_\star=0.000013073+10^{-8}s$. At each fixed mass the center is the exact entrance $x_*(s)$ of the E36-connected orbit. The section follows this center. All norms below are ordinary Euclidean norms in the dimensionless heliocentric positions and momentum proxies.

The [interval check](range_section.py) gives the following uniform bounds, with the inverse norms rounded up for display.

| Quantity | Bound |
|---|---:|
| Time and clockwise angle, $\Vert N^+\Vert_2$ | 0.657760041 |
| Energy and axial angular momentum, $\Vert D_p^+\Vert_2$ | 16894.056367 |
| Transverse angular momenta, $\Vert D_v^+\Vert_2$ | 9640.096121 |
| All four levels, $\Vert D^+\Vert_2$ | 16894.056367 |
| Fixed $J_z$ | $0.00033037807844654186 < J_z < 0.00033037807844654188$ |

## Coverage and branch identification

The [v2 orbit certificate](../trappist-full-orbit/full-range-certificate.json) supplies the same continuous predictor and shooting radius $r=10^{-16}$ on the eight ordered closed cells with boundaries

$$
-1,\quad -2/3,\quad -1/2,\quad -1/3,\quad 0,\quad 1/3,\quad 1/2,\quad 2/3,\quad 1.
$$

The endpoint masses are exactly $0.000013063$ and $0.000013083$. The coverage checker consumes the selected indices in their supplied order. It checks the first lower endpoint, equality of each preceding upper and following lower endpoint, strict positive width, the final upper endpoint, and the prescribed partition. It also checks the affine mass conversion at both endpoints and all seven internal faces with rational arithmetic.

On every cell the checker verifies $0\le q<1$, $Y\ge0$ and $(1-q)r-Y>0$ against the stored exact slack. The maximum $q$ is below $0.509614$ and the minimum slack exceeds $3.92052\times10^{-17}$. Each of the seven joins records the same uniqueness radius and the values of $Y/(1-q)$ from both neighboring cells. Both distances must agree exactly with the corresponding cell calculations, and all lie below $2.00523\times10^{-17}$. At a shared mass both roots lie in one contraction ball about the identical polynomial value. Uniqueness identifies them. The nominal inclusion at $s=0$ then selects the E36 branch over the whole range. The same construction of the entrance section therefore applies on either side of a join.

## Inputs and interval calculation

The replay checks the pinned v2 digest and both sets of 72 derivative references per cell. It verifies the hashes linking the model, predictor, anchor, levels, nominal root and ADM kernel. The numerical geometry uses interval evaluation on each closed cell and the largest inverse norms over all eight. Horner evaluation of the stored degree-12 polynomial encloses each of the 28 planar entrance coordinates. The two fixed phases take their exact rational values. Each free component receives the full $10^{-16}$ shooting error in both directions, and all out-of-plane components of the exact center are zero. The shared mass parameter enters the field, the invariants and the symplectic form.

For the seven-vector of planetary masses $m$, the momentum associated with the proxy $v$ is $(B\otimes I_3)v$, where $B=\operatorname{diag}(m)-mm^T/(1+\sum_i m_i)$. Use the symplectic matrix $O$ with $B\otimes I_3$ in the upper right and its negative in the lower left. The [independent Hamiltonian calculation](../trappist-spatial-returns/independent.py) differentiates $H,J_x,J_y,J_z$ in all 42 directions by first-order series. The code compares these rows against the generators from the pinned ADM field and the three oriented rotations. The comparisons test signs and conventions. The exact identities follow from Hamilton's equations and $J=\sum_i q_i\times p_i$.

Use $D=(dH,dJ_z,dJ_x,dJ_y)$ in row order. At the planar center reflection splits these rows into $D_p$ acting on 28 planar variables and $D_v$ acting on 14 vertical variables. Let $N$ have the positive-time vector $f(x_*)$ and the clockwise generator $c(x_*)$ as columns. On planar pairs $c(x,y)=(y,-x)$, including the proxy pairs. The two rows of $N^TO_p$ are $dH,-dJ_z$. Reversing the sign of the axial row leaves the pseudoinverse norm and the level projection unchanged.

For each two-row matrix $M=D_p,D_v,N^T$, let $a,b$ be lower bounds on the diagonal of $MM^T$ and $c$ an upper bound on the modulus of its off-diagonal. The quadratic form on $(u,v)$ is bounded below by $au^2+bv^2-2c|uv|$. Thus

$$
 \lambda_{\min}(MM^T)\ \ge\ \frac{a+b-\sqrt{(a-b)^2+4c^2}}2>0.
$$

The reciprocal square root bounds the pseudoinverse norm. The block decomposition gives $\Vert D^+\Vert_2=\max(\Vert D_p^+\Vert_2,\Vert D_v^+\Vert_2)$. The phase minor at planar indices 1 and 5 and the level minor at 15 and 17 also exclude zero.

## Rotation and lift

In the vertical block the two tilt columns $T$ have row $(y,-x)$ for each planar position and proxy pair. Their signs obey

$$
 D_v=T^TO_v,\qquad D_vT=\begin{pmatrix}0&J_z\\-J_z&0\end{pmatrix}.
$$

The positive momentum enclosure excludes singularity of this matrix. Fixing $J=(0,0,J_z)$ removes the two tilts transversely, leaving the full 12-dimensional vertical kernel. The only continuous rotations preserving this momentum are axial. Conservation and axial equivariance give $DN=0$ when the columns of $N$ are extended by zeros in the vertical block. Therefore the four levels and two event equations have joint rank six. The horizontal tangent is

$$
 \mathcal H_s=\ker D\cap\ker N^T,\qquad P=I-D^+D-NN^+.
$$

It has 24 planar and 12 vertical dimensions. On the level tangent the kernel of the restricted symplectic form is the span of the two event generators. This follows by taking the symplectic orthogonal of the four level rows and using the invertible tilt pairing. Hence its restriction to $\mathcal H_s$ is nondegenerate.

The affine section imposes $N^T(x-x_*)=0$. For horizontal displacement $u$ write $x-x_*=u+z$ with $z\in\operatorname{im} D^T$. If $E$ is the nonlinear remainder of the four levels after subtracting their center values and $D(x-x_*)$, the lift equation is $z=-D^+E(u+z)$. The correction automatically satisfies the section equations. The nonlinear radius checks supply existence and uniqueness on the declared tube.

## Signed event

Let $y$ be the endpoint after the full nominal period and the exact nominal derotation at this mass. Apply the additional map $C(\theta)\phi_\tau(y)$ with signed time $\tau$ and clockwise axial angle $\theta$. Autonomy and axial equivariance make this the near-period return. Write $w=(\tau,\theta)$, $b=y-x_*$ and call the joint nonlinear remainder $R(b,w)$. The corrected displacement is

$$
 b+Nw+R(b,w),\qquad w=-N^+\big[b+R(b,w)\big].
$$

The signed derivative of $w$ with respect to $b$ at zero is $-N^+$. Thus a positive impulse along either generator requires the opposite adjustment. The corrected endpoint displacement equals $(I-NN^+)(b+R)$, whose norm is at most $\Vert b+R\Vert_2$. Flow preserves the levels and axial rotations preserve the fixed momentum vector. Whenever the output lies in the lift uniqueness tube, its horizontal coordinate is obtained by applying $P$ to this displacement.

## Replay

Run `python -B range_section.py` from this directory for the exact rational bounds. The negative control `python -B range_section.py --corrupt` reverses $dJ_y$ in memory after hash verification and must exit unsuccessfully on the oriented-tilt check. The module entry point `certify()` returns rational bounds. `entrance(left, right)` returns planar coordinates, masses including the star, and the ADM coefficient. `horizontal(left, right, planar)` returns $(P,G,L,N,O)$ in the nominal metric convention, with $G=N^TO$ and $L=G^+$. For the normal block $N=T$ and $P=I-LG$. Supply exact rational subinterval endpoints within $[-1,1]$.

The coverage API `coverage(full, selected)` accepts the pinned v2 certificate dictionary and an ordered list of zero-based cell indices. Its JSON-compatible receipt includes the exact endpoints, the eight normalized and physical mass intervals and the seven common masses. Running `python -B range_section.py --missing-cell` removes index 4 after loading the certificate. The test must exit unsuccessfully with a gap from $s=0$ to $s=1/3$ before cell 5.
