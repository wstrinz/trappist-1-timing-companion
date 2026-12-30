# Holomorphic spatial tube and closing event

The rational replay is `python -B complex_field.py`. It uses the geometry and real derivative estimates of [the spatial field proof](FIELD.md). Give the complexified raw coordinates the Hermitian Euclidean norm. Dot products and cross products in the formulas for the field, energy and angular momentum extend **bilinearly**. Every dot product has modulus bounded by the product of its argument norms. The complex cross product obeys the same estimate by the sum-of-squared-minors identity.

## Domain and field size

Let $x_*$ be any exact nominal state at a real time. Start with a large complex ball of radius $b=0.07$ about $x_*$. For a separation with real length $d$ and perturbation $z$, use $\alpha=\|z\|/d$, overbounded by $b/0.976$ for a star pair and $\sqrt2 b/0.320$ for a planet pair. The real part of the squared separation stays at least $d^2(1-2\alpha-\alpha^2)>0$. Thus the principal square root and its inverse are holomorphic on a neighborhood of the closed ball, with the same choice on overlapping balls. Put $l=\sqrt{1-2\alpha-\alpha^2}$. Use $1/(dl)$ for the inverse distance and $(1+\alpha)/l$ for the direction norm.

In the ADM expressions each internal velocity has norm at most $1.024+(1+s)b$, where $s=\sum m_i$. The checker evaluates the coefficient-zero ADM majorants from [FIELD.md](FIELD.md) with those complex geometry bounds. Each primary acceleration term is bounded by the square of the inverse-distance cap times the direction cap. The planet-pair sum uses total weight $s$. The stellar terms have only star separations, with total weight $s$ and internal velocity of norm at most $s$ times the velocity cap. Including recoil, the two caps $M_N,M_P$ for the Newtonian and 1PN fields satisfy $M_N+M_P<4.808$.

## Complex bilinear estimate at a real state

For $g(d)=d/|d|^3$ at real $d=re$, $|e|=1$, decompose a complex unit input $z=ae+w$ with $e\cdot w=0$. Then

$$
r^4D^2g[z,z]=(6a^2-3w\cdot w)e-6aw .
$$

Putting $u=|a|^2$ bounds the squared norm on the right by $(3+3u)^2+36u(1-u)=36-27(1-u)^2$. For a symmetric complex bilinear form $B$, the identity $4B[x,y]=B[x+y,x+y]-B[x-y,x-y]$ and the Hermitian parallelogram law transfer the repeated-argument cap to arbitrary complex unit arguments. Consequently the real $6/r^4$ cap applies to the complex Hessian at a real state. The same nonnegative block matrix for the Newtonian Hessian works here, including pair differences and stellar recoil.

For any real multilinear map, expanding the complex arguments into real and imaginary parts gives a complex norm bound of $(\sqrt2)^k$ times its real norm in degree $k$. Use this for the 1PN Hessian and the third derivatives of both fields at the real state. The first derivative at a real point has exactly the real Euclidean operator norm by real singular-value decomposition.

## Complex offsets and levels

Let $p=10^{-5}$. For arbitrary complex unit vectors $u,v,w$, consider the field at $x_*+\sigma u+\eta v+\zeta w$ on the polydisk of radii $h,h,R$ with $h=0.0175$ and $R=0.035$. Since $2h+R=b$, the vector-valued Cauchy estimate bounds the coefficient of $\sigma\eta\zeta^k$ by $M/(h^2R^k)$ for either field. The sum with $k\ge2$ at $|\zeta|\le p$ is bounded by

$$
\frac{M}{h^2}\frac{(p/R)^2}{1-p/R}.
$$

The constant and degree-one terms use the preceding Hessian and third derivative estimates. The resulting joint Hessian bound $B<6.129$ holds on the entire complex tube. Integrating along the complex displacement gives $L\le L_{\rm real}+pB<2.025$ for the first derivative and $F\le F_{\rm real}+pL<2.960$ for the field. The same $pB$ allowance applies to the Hermitian part of the Jacobian in either time direction.

The Hamiltonian gradient identity with the constant mass matrix extends holomorphically, and the angular momentum Hessian uses the complex cross-product estimate. Thus the combined complex Hessian of $(H,J_x,J_y,J_z)$ has norm at most $m_{\max}\sqrt{L^2+1}<0.000101908$. The field and level formulas apply along the spatial flow as long as it stays inside the tube. For longer real integration intervals, the confinement argument supplies this inclusion.

The rotation calculation also calls the same proof with $p=10^{-4}$ and $\tau=10^{-5}$. This gives $B<6.265$, $L<2.026$, $F<2.960$ and the four-level Hessian below $0.000101953$. The transport logarithmic norm is needed only on the real nominal solution and can still use the smaller-pad bound there. On this larger tube the short-event Hessian below is less than 12.762.

## Short complex event

Take the already derotated endpoint $x$ with $\|x-x_*\|\le\tau$, complex adjustment time $t$ and complex axial angle $a$, both of modulus at most $\tau=10^{-6}$. The integral equation on $s\in[0,1]$ for $y'=t f(y)$ maps the closed sup ball of radius $p$ about $x_*$ strictly inwards since $\tau+\tau F<p$. Its contraction factor is at most $\tau L<1$. Picard iteration converges locally uniformly and gives holomorphic dependence on $x,t$. The time derivative identity $\partial_t\phi_t=f(\phi_t)$ follows by differentiating the integral equation or by analytic continuation.

The real event Hessian block estimates carry over with $E=1/(1-\tau L)$ and $V=\tau B E^3$. A complex axial rotation and its first two derivatives have norms bounded by $\exp(|a|)\le 1/(1-\tau)$ from the exponential series and the unit-norm generator. Thus with $S$ the state cap on the pad, the matrix

$$
\frac1{1-\tau}
\begin{pmatrix}V&LE&E\\ LE&LF&F\\ E&F&S\end{pmatrix}
$$

bounds the complex Hessian blocks of the corrected endpoint in order $(x,t,a)$. Its largest row sum is below 12.761. This is a Euclidean bilinear bound on all joint arguments, valid through zero time and for either sign of the real adjustments.
