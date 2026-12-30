# Cubic correction of the squared distance

The exact symplectic map admits a choice of invariant linear metric that cancels the potential small denominator in the cubic energy equation. The calculation uses one common scale on the planar and normal subspaces. It needs a bound on the quadratic part of the corrected return and on the cubic Taylor remainder. It does not require an array of third derivatives.

## Nominal spectral bounds

Run `python -B homological.py` with python-flint 0.9.0. The [checker](homological.py) reads the SHA-256 pinned E36 score, planar spectral defect, vertical return and vertical basis from the combined replay. It also checks the nominal center and chart of the vertical pilot. As with the rest of this replay, the underlying interval integrations are inputs. The eigenvalues are those of the exact reduced derivative $A$, since the horizontal and archived quotient coordinates describe the same linear map up to conjugacy.

In the archived planar basis write $A=D+E$ with $D$ diagonal and $|E|\le U$ entrywise. The original disks are too wide to resolve one nearly resonant triple. For each center $d_i$ the checker constructs separate positive weights $w$ and a radius $r_i$ satisfying

$$
(Uw)_i<r_i w_i,\qquad
(Uw)_j<(|d_i-d_j|-r_i)w_j\quad(j\ne i).
$$

Weighted row dominance on that circle excludes eigenvalues of $D+tE$ for every $0\le t\le1$. Each of the 24 disjoint circles therefore contains exactly one eigenvalue. For the vertical return, the replay multiplies the stored matrix enclosure into the supplied basis and verifies 12 disjoint Gershgorin disks. Since the derivative is an isometry in the positive invariant metric from the reduction, the chord to 1 bounds the absolute principal eigenangles. All satisfy

$$
0.02078 < |\theta| < 0.49761.
$$

As a separate check, for every unordered triple with repetition the code encloses $|1-\lambda_i\lambda_j\lambda_k|$ by multiplying the three disks with all cross terms. The lower bound exceeds $0.000121$ for three planar factors and $0.0049$ for one planar and two normal factors. These are the parity-allowed cases by equatorial reflection. The proof below also works at a vanishing sum of angles.

## Choice of norm

Let $\omega_x$ be the pullback of the ambient symplectic form by the nonlinear section lift at displacement $x$, with any fixed positive scale $c$ included. The corrected local return $F$ preserves this form. Indeed the fixed-time flow and constant rotations preserve the ambient form. The derivatives of the time and axial angle corrections add multiples of the time and axial generators. Pairing either generator with a tangent to the common levels gives zero by the Hamiltonian identities for energy and $J_z$. Both generators themselves are tangent there, since the transverse angular momenta vanish. This removes the mixed and generator-generator terms from the pullback. Equality as germs near the center suffices for the following Taylor identities.

Write $\Omega=\omega_0$, $L=\log A$ on the principal branch and $K=\Omega(A-A^{-1})$. The section checks $K>0$. Since $A$ is $K$-orthogonal with principal eigenangles strictly smaller than $\pi$, its logarithm is real and skew-adjoint in $K$. The positive symmetric metric

$$
G=\Omega L=\tfrac12 K\,\frac{2L}{A-A^{-1}}
$$

acts relative to $K/2$ by the spectral factors $\theta/\sin\theta$. They increase with $|\theta|$ in this range and lie between 1 and 1.0426. Thus the bounds hold for the exact metric even if the replay uses a scaled approximation to $K$ to measure operators. In $G$, $e^{tL}$ is an isometry for every real $t$. In this norm

$$
\|L\|\le a=0.49761,\qquad
\|\Omega\|=\|L^{-1}\|\le 1/b,\qquad b=0.02078.
$$

The last equality uses $\Omega=G L^{-1}$. If the ambient form has been scaled by $c$, then $\Omega$, $K$, $G$ and $T$ below all include that same scale.

## Cancellation at degree three

Write $F(x)=Ax+B(x,x)+R(x)$, where $B=D^2F(0)/2$ is symmetric, and define $T(w;u,v)=D\omega_0[w](u,v)$. For a lift $\ell$ and constant ambient form $\omega_{\rm amb}$, the product rule gives

$$
T(w;u,v)=c\left[\omega_{\rm amb}(\ell''(w,u),\ell' v)
 +\omega_{\rm amb}(\ell' u,\ell''(w,v))\right]
$$

at zero. Put $W(u,v,w)=\Omega(u,A^{-1}B(v,w))$. Let $\mathcal R$ apply $A$ to all three input slots of any trilinear form. In the equation $F^*\omega=\omega$ the coefficient linear in $w$ is

$$
2[W(u,v,w)-W(v,u,w)]
=T(w;u,v)-T(Aw;Au,Av).
$$

Here the minus sign follows from $\Omega(B(w,u),Av)=-W(v,u,w)$. Average $W$ over which argument is first to obtain its symmetric part $S$. Subtracting the average gives

$$
W=S+(I-\mathcal R)U,\qquad
U(u,v,w)=\tfrac16[T(w;u,v)+T(v;u,w)].
$$

Define $\mathcal D$ by applying $L$ once in each slot and summing. Then $\mathcal R=e^{\mathcal D}$, $\|\mathcal D\|\le3a$ in trilinear operator norm, and $e^{t\mathcal D}$ is an isometry. For a homogeneous cubic correction choose

$$
P(x)=\tfrac23[h(\mathcal D)S](x,x,x)-2U(Lx,x,x),
\qquad h(z)=\frac{z}{e^z-1},\quad h(0)=1.
$$

The operator $\mathcal R$ commutes with inserting $L$ in any slot. Since $S$ is symmetric, $(\mathcal DS)(x,x,x)=3S(Lx,x,x)$. The difference $P(Ax)-P(x)$ is exactly $2W(Lx,x,x)$. This is $-2\langle Ax,B(x,x)\rangle_G$, since $\Omega(Lx,y)=-\Omega(x,Ly)$. Consequently the degree-three change of $\|x\|_G^2+P(x)$ vanishes.

To bound $h$ without a small denominator, factor $h(z)=e^{-z/2}g(z)$ with $g(z)=(z/2)/\sinh(z/2)$. The even Taylor coefficients of $g(iy)=(y/2)/\sin(y/2)$ are nonnegative. This follows by iterating the double-angle identity, which writes the latter as a limit of products of $\sec(y/2^j)$ for $j\ge2$. The series of $\sec$ has nonnegative coefficients by $\sec'=\sec\tan$ and $\tan'=1+\tan^2$. The residual factor tends to 1 locally uniformly near zero. The Taylor radius of $g$ is $2\pi>3a$, so absolute summation and the isometry of $e^{-\mathcal D/2}$ give

$$
\|h(\mathcal D)\|\le\frac{3a/2}{\sin(3a/2)}.
$$

With $\beta\ge\|B\|$, $\eta\ge\|T\|$, all inputs measured in $G$, the cubic admits a trilinear representative of norm at most

$$
p=\frac{2}{3b}\frac{3a/2}{\sin(3a/2)}\,\beta+\frac{2a}{3}\eta
\ \le\ 35.266842\,\beta+0.33174\,\eta.
$$

This estimate uses $\|S\|\le\|\Omega\|\beta$ and $\|U\|\le\eta/3$. A separate metric scale for each block would invalidate this use of the spatial pullback.

## Scalar recurrence

If $\|R(x)\|_G\le C s^3$ for $s=\|x\|_G\le r$, put $D=\beta+Cr$. The corrected energy $E(x)=s^2+P(x)$ obeys

$$
s^2(1-ps)\le E(x)\le s^2(1+ps),\qquad
E(F(x))-E(x)
\le \left[2C+D^2+3pD(1+Dr)^2\right]s^4 .
$$

For the last term, telescope the three slots between $Ax$ and $F(x)$ using $\|F(x)-Ax\|\le Ds^2$. A first-exit test may use $\|F(x)\|\le r(1+Dr)$ on the very step leaving the trial ball, before using the lower energy bound there. The estimate controls a finite number of corrected returns while the section and lift remain in their certified domains.
