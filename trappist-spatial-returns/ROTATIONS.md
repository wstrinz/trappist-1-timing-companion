# Bounds using the individual rotations

Throughout this argument a real unit direction in the exact $G$ metric is fixed, and the input is that direction times a complex scalar $\zeta$ of modulus $s\le r$. The real linear solution along this direction is $l(t)$. The fixed-time endpoint includes the archived rotation. The output dual is $p(t)=X(T,t)^TW^T b$ for any Euclidean unit functional $b$. The linear solution and dual can both be taken real for operator bounds of real matrices. Their Hermitian extensions have the same singular values. In complex estimates on nonlinear forces one may take a complex output functional and use the bilinear extension of the pairing.

## Linear and adjoint comparisons

Write $f=f_K+g$ where the independent Kepler fields are $f_{K,i}=(v_i,-q_i/|q_i|^3)$. Let $J$ generate clockwise rotations, vanishing on the vertical coordinate. At each knot and for each planet, [moving.py](moving.py) fits the linear variation to $\alpha_i(Jq_i,Jv_i)$ and the adjoint to $\gamma_i(-Jv_i,Jq_i)$, using the two orthogonal block representations. The coefficients are linear functionals of the respective inputs. They are held constant on that nearest-knot cell. A midpoint product applied to the initial frame gives a proposed linear map at the knot. Duhamel bounds its error by the initial frame error transported by $D_{j0}$ plus the sum of the panel defects on the midpoint solutions transported by $D_{j,k+1}$. For the adjoint the propagation is reversed and transposed. All errors are assigned to the residual. The vertical block is entirely residual. Because the planar and vertical images are orthogonal, a maximum combines their bounds.

Let $d_i,R_i$ bound the nominal lengths $|q_i|$ below and above, $d_{ij}$ the pair floors and $s_i$ a bound on $|(q_i,v_i)|$. Set $c_i\ge|\alpha_i|$. Let $g_i^*$ bound the Euclidean norm of the perturbing field on planet $i$ by the sum of pair accelerations, the stellar recoil and the 1PN cap. Let $H_{ik}$ bound the block norm of $D_k g_i$. Add $2m_k/d_k^3$ for recoil and the 1PN Jacobian cap in every block. Each $k\ne i$ adds $2m_k/d_{ik}^3$ in both columns $i,k$. The adjoint uses $H^T$.

Each fitted rotation commutes with the primary field alone. Its error solves the primary variational equation with forcing bounded by
$$
c_i g_i^*+\sum_k H_{ik}(s_k c_k+e_k),
$$
where $e_k$ bounds the residual on planet $k$. This follows by differentiating $(Jq,Jv)$ along the full solution. The adjoint identity follows by differentiating $(-Jv,Jq)$ and using symmetry of the primary acceleration derivative. In either direction the primary logarithmic norm is bounded by $L_i=(1+2/d_i^3)/2$. The code checks strict simultaneous upper bounds $e_i$ by adding the propagated initial error $e^{L_i t}e_i(0)$ and multiplying the displayed forcing by $(e^{L_i t}-1)/L_i$ at the largest distance from the knot. First exit proves the comparison on the entire cell.

For the [first energy checkpoint](energy-checkpoint.json), [body.py](body.py) subdivides each half-cell into 16 intervals and uses these bounds at their far edges. If the post-linear displacement, divided by $s$, is bounded by $z$, the position variations have caps $c_iR_i+e_i+z$. The primary quadratic force contributes at most three times their squares divided by $d_i^4$. The pure tangential input to the primary acceleration Hessian gives a radial vector, which pairs to zero with the tangential part of the adjoint velocity. The projected bound therefore pairs that term only with the adjoint residual. This eliminates the product of the two leading caps from the expanded expression. The remaining nonnegative coefficients include the direct mutual forces, recoil, the complex offset and the 1PN term. Integrating these quadratic polynomials with $z=s E_t C_i$ gives the two rows of [body gains](body-gains.json) for every cell. The first is multiplied by $E_t$ for transport to the knot. The second already includes the output functional. The strict triangular inequalities in [body.py](body.py) bound $C_i$ in exactly the first-exit argument of [PROOF.md](PROOF.md).

## A rotation identity for the quadratic coefficient

For the final calculation put $A=\operatorname{diag}(\alpha_i J)$ on positions and proxies, constant inside the cell. Here $A$ is a local rotation generator. Write $x$ for the nominal state, $h=l-Ax$ and
$$
B=A l-\tfrac12 A^2 x=A h+\tfrac12 A^2 x.
$$
Differentiating equivariance of $f_K$ gives $D^2 f_K[Ax,l]=A Df_K\,l-Df_K\,A l$ and $D^2 f_K[Ax,Ax]=A^2 f_K-Df_K\,A^2 x$. Consequently
$$
\tfrac12 D^2 f[l,l]-(\partial_t-Df)B=
\tfrac12 D^2 f_K[h,h]+\tfrac12 D^2g[l,l]
-(A Dg-Dg A)l+\tfrac12(A^2g-Dg\,A^2x).
$$
This identity uses only the exact primary symmetry. The right side is bounded by [quadratic.py](quadratic.py) on the real nominal orbit. For $X_i=s_i c_i+e_i$, the last two terms together have block cap
$$
\tfrac12 c_i^2 g_i^*+\sum_k H_{ik}\left[(c_i+c_k)X_k+\tfrac12 c_k^2 s_k\right].
$$
For the first term use $3e_i^2/d_i^4$. For the second, use the pair position sums and stellar recoil from the quadratic force bounds and the real 1PN Hessian times $\|X\|_2^2/2$. The raw norm combines block lengths in quadrature. The projected norm pairs accelerations with the velocity part of the adjoint and the commutators with the whole block.

At a face between two cells the jump is $(A_+-A_-)(h_++h_-)/2$. The difference of coefficients on planet $i$ has modulus at most $(e_i^++e_i^-)/d_i$, by evaluating $h_+-h_-$ on the common planar position. Thus the jump has norm at most $(e_i^++e_i^-)^2/(2d_i)$ in that block. The two endpoints use the corresponding bounds on $A h+A^2 x/2$. The resulting quadratic coefficient of the full corrected return includes these boundary terms, the integral, the lift and the event. At zero correction the pure endpoint Hessian of the short event vanishes.

For the level contribution, the primary energy Hessian is $-\Omega_a D f_K$. Bound the rest by $m_{\max}\|Dg\|$, then restrict the Hessians to the two linear input frames. The axial Hessian uses the axial generator. A transverse angular-momentum Hessian has only mixed planar and vertical blocks, so their **combined vector** norm is bounded by $m_{\max}\|U_p\|\|U_v\|$ using $2xy\le x^2+y^2$ on the two input lengths. Combine all levels in quadrature to obtain $b_2$. The quadratic lift coefficient is bounded by $\|D^+\|b_2/2$. Its unhalved second derivative factors as $-D^+$ applied to the restricted Hessian. Hence $\|D\omega_0\|\le 2c\|U_0^T\Omega_a D^+\|b_2$ for the common form scale $c$.

## Analytic remainder with the same rotation removed

Let $\delta$ be the full displacement from the nominal trajectory, and put $\eta=(\delta-\zeta l)/\zeta^2-B$. The removable value at zero is understood. The forcing for $(\partial_t-Df)\eta$ consists of the preceding right side and a term bounded by
$$
s M_i b + \tfrac12 H_2 s^2 b^2 + s H_3 (u+s b)^3 ,
\qquad b=\|B\|_{\rm upper}+E_t C_i.
$$
Here $u\ge\|l\|$, $\|\eta(t)\|\le E_t C_i$ is the proposed bound in cell $i$, and $M_i$ bounds the mixed Hessian with one linear argument. The primary mixed cap in each row is $6(c_iR_i+e_i)/d_i^4$ with the analogous recoil sum, and each direct pair uses the sum of the two position caps times $6\sqrt2\,m_j/d_{ij}^4$. The complexified 1PN Hessian adds at most twice its real norm times $u$. $H_2$ bounds the complex bilinear Hessian at the real nominal state. For $H_3$ use $\sqrt8$ times the real third derivative cap divided by six, plus $M p/[0.07^4(1-p/0.07)]$ for orders four and higher. This follows from the field bound $M$ on the analytic disk of radius 0.07. Here $p=10^{-4}$ is checked by first exit.

[primitive.py](primitive.py) integrates these nonnegative polynomials using the exact exponential moments on a half-cell, with outward rounding. To bound the contribution at the nearest knot, include one extra factor $E_t$. Add the incoming jump transported to that knot and the contribution from the real quadratic identity. Denote the resulting bound by $F_i(C_i)$. With $D_0$ the analytic lift bound and the initial boundary term $B_0$, the test is
$$
C_i>D_{i0}(D_0+\|B_0\|)+\sum_{j<i}D_{ij}F_j(C_j)+F_i(C_i).
$$
The triangle inequality covers a partial cell and either side of each jump. The output uses the adjoint estimates directly, so the extra exponential for transport to a knot is unnecessary there.

The auxiliary expression $B$, its jumps and the signed integral of the real quadratic identity contribute only to degree two. From degree three onward there are three analytic contributions to the projected map. These are the linearly transported lift correction, the integrated excess above the quadratic identity, and the short-event remainder. Each has its own disk bounds in [the certificate](certificate.json). Cauchy's estimate on each disk separately and summation of the best bounds give the coefficient upper bounds used by the [finite logarithm](MODIFIED.md). These linewise estimates suffice because the real homogeneous Taylor coefficients are symmetric multilinear maps on the free Hilbert space.
