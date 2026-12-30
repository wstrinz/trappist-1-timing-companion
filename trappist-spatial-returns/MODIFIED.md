# Modified energy through finite order

[The checker](modified.py) bounds the coefficients of an auxiliary energy using scalar nonnegative series. It forms neither high-order tensors nor trajectories of the auxiliary vector field. Use `python -B modified.py` to replay the nominal spectral bounds and the scalar arithmetic fixtures. The fixtures use synthetic nonlinear bounds. The spatial return certificate supplies the physical estimates to `modified.energy`.

## Inputs and normalization

Let $F(0)=0$ be the corrected section map in the 36 free coordinates, $A=DF(0)$ and $\omega$ the pullback of the scaled symplectic form. The [degree-three argument](HOMOLOGICAL.md) establishes $F^*\omega=\omega$ as germs, the real principal logarithm $L=\log A$, and the positive metric $G=\omega_0 L$. Use this same metric throughout. With $a=0.49761$ and $b=0.02078$ we have

$$
\|L\|\le a,\qquad\|\omega_0\|\le 1/b,\qquad \|e^{tL}\|=1\quad(t\in\mathbb R).
$$

The inputs $R>0,\beta\ge0$ require the map to be holomorphic on each complex line disk $z=\zeta x$ with $x$ real and $\|x\|_G=1$, $|\zeta|\le R$, and $\|F(z)-Az\|_G\le\beta R^2$. The form inputs require $\|\omega_z-\omega_0\|\le V$ on analogous disks of radius $R_\omega$. For the latter bound the two slots of the form may be restricted to real unit directions. Complex vector norms here are Hermitian extensions. Bounds on open disks with uniform estimates suffice by a limit from inside.

Use the dimensionless map $f(x)=F(Rx)/R$ and form $\widetilde\omega_x=\omega_{Rx}$, so $f^*\widetilde\omega=\widetilde\omega$. Write $f(x)=Ax+\sum_{j\ge2} f_j(x)$ and $\widetilde\omega=\sum_{j\ge0}\omega_j$ by homogeneous degree. Cauchy's inequality gives

$$
\|f_j\|\le \tau=\beta R\quad (j\ge2),\qquad
\|\omega_j\|\le V(R/R_\omega)^j\quad (j\ge1).
$$

The norms refer to the multilinear Taylor coefficients, including the factorial divisors. The symmetric slots describing the dependence on $x$ can be bounded on repeated real unit arguments by the real Hilbert-space polarization result explained in [FIELD.md](FIELD.md). Apply this first for fixed form arguments or a fixed real unit output functional and then take the supremum. Optional bounds on the second and third map coefficients and first form coefficient in the original coordinates multiply by $R,R^2,R$ respectively. The maximum principle applied after dividing the nonlinear map by $\zeta^2$ gives the additional point estimate $\|F(x)-Ax\|\le\beta\|x\|^2$ inside $R$.

Additional certified disks $(R_i,\beta_i)$ for the same map, including the original $(R,\beta)$, improve the coefficients independently. For each $2\le j\le m$ take the minimum of $\beta_i R(R/R_i)^{j-2}$ over all disks. This follows from Cauchy's inequality at zero even for $R_i<R$. For the uniform bound on all degrees $j\ge m+1$ replace $\tau$ by

$$
\tau_{\rm tail}=\min_{R_i\ge R}\beta_i R(R/R_i)^{m-1}.
$$

Restricting to $R_i\ge R$ makes every subsequent power of $R/R_i$ harmless. These operations rely on the same Taylor germ in every disk, as supplied by uniqueness of the lift and event near the center.

The final calculation also uses a decomposition $F(x)=Ax+Q_2(x)+\sum_\nu H_\nu(x)$, where $Q_2$ is homogeneous quadratic and the three $H_\nu$ are the transported lift, integral excess and short event defined in [the rotation argument](ROTATIONS.md). The decomposition can be taken separately on each line. For $j\ge3$ the quadratic term drops out. If $\|H_\nu(\zeta x)\|\le b_{\nu i}R_i^2$ on disks of radii $R_i$, a second upper bound on $\|f_j\|$ is

$$
\sum_\nu\min_i b_{\nu i} R (R/R_i)^{j-2}.
$$

For the tail $j\ge m+1$ restrict the minimum to $R_i\ge R$ and replace the exponent by $m-1$. These extra estimates bound the higher coefficients only. The direct outgoing point estimate always uses the complete map bound.

## The finite logarithm

Choose an energy degree $3\le m\le12$. Construct a polynomial vector field $Z(x)=Lx+\sum_{k=2}^{m-1} Z_k(x)$ such that the time-one germ $\Phi^1$ agrees with $f$ through degree $m-1$. These are Taylor identities at the fixed point. They require no assertion that the full formal logarithm converges.

Suppose the lower degrees have already been matched. The new coefficient $Z_k$ contributes to the degree-$k$ flow coefficient, after left multiplication by $A^{-1}$, exactly

$$
\int_0^1 e^{-tL}Z_k(e^{tL}x)\,dt
=\left(\int_0^1e^{t\mathcal D_k}\,dt\right) Z_k(x).
$$

Here $\mathcal D_k$ inserts $L$ into each of the $k$ input slots in turn, sums the results, and subtracts $L$ acting on the output. The induced group is isometric and $\|\mathcal D_k\|\le(k+1)a<2\pi$. The analytic inverse of the average is $h(\mathcal D_k)$ for $h(z)=z/(e^z-1)$ with its removable value at zero. As in the cubic proof the operator norm is at most

$$
c_k=\frac{(k+1)a/2}{\sin((k+1)a/2)}.
$$

The code verifies positivity and encloses each factor in interval arithmetic. This inversion remains valid at exact internal resonances with zero summed angle. The degree limit keeps every sum strictly inside the first nonzero pole.

For scalar bounds $z_j\ge\|Z_j\|$, write $z_1=a$. In the moving frame $e^{-tL}\Phi^t(x)$ the degree-$j$ nonlinearity has norm at most $z_j$, uniformly in real $t$. Before introducing $Z_k$, the degree-$k$ term in the time-one flow is therefore bounded by the degree-$k$ coefficient $\rho_k$ of the scalar time-one map

$$
y'=\sum_{2\le j<k} z_j y^j .
$$

Indeed the integral equation for each homogeneous term uses only lower-degree terms as inputs to these multilinear maps. Taking norms at each such substitution gives the same recurrence with nonnegative coefficients. The code computes $\rho_k$ by applying $\big[(\sum_{2\le j<k}z_j y^j)\partial_y\big]^n/n!$ to $y$ and summing $1\le n<k$. Each differentiation and multiplication raises the minimum degree by at least one. Thus $z_k=c_k(\|f_k\|_{\rm upper}+\rho_k)$ suffices. All rounding of the bounds is upward.

## Why the logarithm supplies an energy

The flow agrees with $f$ through degree $m-1$, so $(\Phi^1)^*\widetilde\omega-\widetilde\omega$ vanishes through degree $m-2$ in its base point. It equals

$$
\int_0^1(\Phi^t)^*\mathcal L_Z\widetilde\omega\,dt.
$$

For each $0\le j\le m-2$, assume the lower homogeneous degrees of $\mathcal L_Z\widetilde\omega$ vanish. The degree-$j$ coefficient of this integral is the average of the degree-$j$ term under $e^{tL}$ applied to its $j$ base slots and its two form slots. The corresponding generator has norm at most $(j+2)a<2\pi$ and its group is isometric. The same analytic inverse proves the degree-$j$ term is zero, completing induction.

The form is closed because it is a pullback of the ambient symplectic form followed by constant scaling. Hence the one-form $-2\iota_Z\widetilde\omega$ is closed through degree $m-2$ after exterior differentiation, by Cartan's identity. Integrating its degree-$k$ coefficient along radial lines gives an energy of degree $m$ with

$$
P_{k+1}(x)=-\frac{2}{k+1}\sum_{j=0}^{k-1}\omega_j(x)\big(Z_{k-j}(x),x\big),\qquad 1\le k\le m-1.
$$

In particular $P_2=\|x\|_G^2$. The differential of $P=\sum P_j$ agrees with $-2\iota_Z\widetilde\omega$ through degree $m-1$. Evaluating it on $Z=O(\|x\|)$ gives zero through degree $m$ by skew symmetry. Thus $P(\Phi^1(x))-P(x)$ vanishes through degree $m$. The same holds for $P(f(x))-P(x)$ because $DP(0)=0$ and the germs agree through degree $m-1$. Symmetrizing the displayed products does not increase their multilinear norm, so

$$
p_2=1,\qquad p_{k+1}=\frac2{k+1}\sum_{j=0}^{k-1}\|\omega_j\|_{\rm upper}z_{k-j}
$$

bound the energy coefficients. At $m=3$ this reproduces the cubic estimate with the same spectral constants.

## Bounds on the full analytic return

The energy in the original scale is $E(x)=R^2P(x/R)$. For $s=\|x\|_G$ put $t=s/R$ and $\delta(s)=\sum_{j=3}^m p_j t^{j-2}$. The energy is between $(1-\delta(s))s^2$ and $(1+\delta(s))s^2$. For $0\le t<1$ use the nonnegative map series

$$
g(t)=t+\sum_{j=2}^m \|f_j\|_{\rm upper}t^j+\tau_{\rm tail}\,t^{m+1}/(1-t).
$$

Since the exact energy drift has zero coefficients through degree $m$, an upper bound on its absolute value is

$$
D(s)=R^2\sum_{j=2}^m p_j [g(t)^j]_{>m}.
$$

Here $[\,]_{>m}$ retains all terms of degree strictly greater than $m$. The code computes this tail with nonnegative operations. If $g^j=C_j+t^{m+1}D_j$ with $C_j$ the degree-$m$ prefix, then $D_1=\tau_{\rm tail}/(1-t)$ and

$$
D_j=D_{j-1}g + C_{j-1}D_1 + [C_{j-1}C_1]_{>m}/t^{m+1}.
$$

This also proves $D(s)\le(s/r)^{m+1}D(r)$ whenever $0\le s\le r<R$.

## Return-count test

For an outer radius $r$ let $r_+$ be the minimum of $R g(r/R)$ and the direct bounds $r(1+\beta_i r)$ from disks with $R_i\ge r$. Every tentative next iterate of a point within $r$ has norm at most $r_+$. Require $\delta(r_+)<1$. A lower barrier $H\le r^2(1-\delta(r_+))$ ensures any such iterate with $E<H$ lies strictly inside $r$. The distortion estimate is polynomial and applies even if $r_+\ge R$.

For $e=E/H$ and $s\le r$, we have $s^2/r^2\le e$. Consequently the normalized energy satisfies

$$
e_{\rm next}\le e+d e^{1+k},\qquad d=D(r)/H,\quad k=(m-1)/2.
$$

For positive energies, $e_{\rm next}^{-k}\ge e^{-k}-kd$ by convexity of $(1+x)^{-k}$. A zero energy inside $r_+$ occurs only at the fixed point. Thus for an initial radius $s_0\le r$ it suffices to verify

$$
\left(\frac{s_0^2(1+\delta(s_0))}{H}\right)^{m-1}(1+kNd)^2<1 .
$$

This implies $e<1$ at every one of the next $N$ returns, including the tentative exit step, which closes the induction. The section and lift tests must apply on the entire chosen outer ball. The optimizer uses floating point only to select a trial outer radius. The final energy, distortion, normalization, initial radius and strict test all use rational arithmetic with directed dyadic rounding.
