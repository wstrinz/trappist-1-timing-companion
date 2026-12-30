# Field, levels and signed event over the full mass interval

Run `python -B range_field.py` for rounded diagnostics. The proof uses rational values from `range_field.certify()` and outward integer square roots. For every real $s\in[-1,1]$, set $m_d/m_\star=0.000013073+10^{-8}s$. All bounds use dimensionless raw Euclidean coordinates, with Hermitian norms on their complex extensions. Derivatives are in the state and event variables at fixed mass. The same bounds apply on the entire closed interval.

| Quantity | Uniform upper bound |
|---|---:|
| Field norm $F$ | 2.284648 |
| Field derivative $L$ | 2.098087 |
| Two-sided logarithmic norm | 1.549084 |
| Field Hessian $B$ | 6.435296 |
| Combined Hessian of $(H,J_x,J_y,J_z)$ | 0.000104881 |
| Joint Hessian of the signed event | 12.001927 |
| Half the excess Hessian norm for the body comparison | 0.000243444 |

The field and level bounds hold on a **complex Euclidean ball of radius $10^{-5}$** about every point of every reference orbit in the interval. For the event each of the derotated endpoint displacement, time correction and rotation correction may have norm at most $10^{-6}$. The event derivative norms use the joint Euclidean domain.

## Inherited reference and real-time geometry

The replay pins the [full-range certificate](../trappist-full-orbit/full-range-certificate.json), its [shooting polynomial](../trappist-full-orbit/family-polynomial.json), the [model chart](../trappist-mass-continuation/inputs/chart35-proposal.json) and the [ADM kernel](../trappist-mass-continuation/pilot31.py). The inherited premise is the connected full-orbit contraction with the two entrance phases imposed exactly. The checker verifies coverage from $-1$ to $1$ by the adjacent closed cells, checks $Y<(1-q)10^{-16}$ on each and uses $10^{-16}$ as the componentwise uncertainty of the exact knots and period. The family polynomial supplies a uniform $150<T<151$. Every real time on one of the 72 panels therefore lies within $h=1.05$ of a knot. The final knot in forward physical coordinates is the entrance up to axial rotation. All the scalar knot bounds used here are invariant under this rotation.

Write the raw state as $(q_i,v_i)_{i=1}^7$, each block containing seven triples. The star has unit mass, the mass sum over planets is $s_m$, and $w_i=v_i-c$, $w_0=-c$, $c=\sum_i m_i v_i/(1+s_m)$. In the kernel the position derivative is $V_i-V_0$ and $w_i'=P_i$. Pairwise balance gives $v_i'=P_i-P_0$. Write the raw field as $(v,a(q))+f_P$, where $f_P$ includes the 1PN coefficient. The Newtonian acceleration consists of the stellar term $-q_i/r_i^3$, the direct planet terms and the common stellar recoil $-\sum_jm_j q_j/r_j^3$.

The following strict bounds are tested simultaneously on the real reference trajectories. The seven rows are in planet order. Pair floors are the gaps between radial intervals, all greater than 0.33.

| Planet | Lower $l_i$ | Upper $u_i$ | Proxy speed $v_i$ bound |
|---|---:|---:|---:|
| b | 0.985 | 1.015 | 1.05 |
| c | 1.35 | 1.39 | 0.89 |
| d | 1.90 | 1.96 | 0.76 |
| e | 2.48 | 2.60 | 0.66 |
| f | 3.25 | 3.43 | 0.58 |
| g | 4.00 | 4.15 | 0.53 |
| h | 5.30 | 5.45 | 0.46 |

For each planar knot vector use $x+s v+\Delta$, where the first two polynomial coefficients give $x,v$. The remaining absolute coefficient sums in each component plus the shooting uncertainty give a Euclidean error bound. For the physical velocity $q_i'$ add $\|f_P\|$ to the proxy error. For dot and planar cross products the checker combines the signed linear terms before taking their absolute value, then bounds the quadratic and error terms. The resulting 504 initial radius, radial-speed, angular-momentum and proxy-speed enclosures each apply uniformly across the mass interval.

Work up to a first possible exit from this common set, in either time direction from a nearest knot. The following bounds on $f_P$ and $Df_P$ use only the proposed envelopes and are valid up to that time. For pair floors $d_{ij}$ and $b_k$ bounding the order-$k$ 1PN derivative, the identity $q'_i=v_i+(f_P)_{q_i}$ gives

$$
 q_i''=-q_i/r_i^3+e_i,\qquad
 |e_i|\le \sum_{j\ne i}m_j/d_{ij}^2+\sum_jm_j/l_j^2+b_0+b_1 F_{\rm real}
 =:\epsilon_i .
$$

Here $F_{\rm real}$ uses the seven speed caps, primary accelerations and the same pair and recoil estimates, plus $b_0$. The change of $q_i\times q_i'$ is at most $\delta=u_i\epsilon_i h$. With initial angular momentum length $K$, $z=r_i-r_i(0)$ satisfies

$$
 |z''|\le C|z|+D,\quad C=l_i^{-3},\quad
 D=C\big(|K^2-r_i(0)|+\delta(2K+\delta)\big)+\epsilon_i
$$

by the radial acceleration identity. Double integration yields

$$
 |z|\le Z=\frac{h|r_i'(0)|+h^2D/2}{1-Ch^2/2},\qquad
 |v_i|\le
 \sqrt{(|r_i'(0)|+h(CZ+D))^2+((K+\delta)/l_i)^2}+b_0 .
$$

The script verifies every denominator is positive. Each initial radial interval expanded by $Z$ stays strictly inside the proposed interval, and both the initial and propagated proxy speeds satisfy their caps. The smallest margin among the expanded radius and propagated speed checks exceeds 0.00875. This excludes a first exit and proves the envelopes on both halves of every panel.

## Complex field bounds

Let $p=10^{-5}$. On a complex ball of radius $p$ about any real point of the above set, a star separation changes by at most $p$ and a pair separation by at most $\sqrt2 p$. For real separation length at least $d$ and increment at most $e$, put $\alpha=e/d$ and $g=\sqrt{1-2\alpha-\alpha^2}$. The real part of the bilinear squared distance is at least $d^2 g^2>0$. The principal branch is holomorphic, with inverse-distance bound $I=1/(dg)$ and direction norm bound $n=(1+\alpha)/g$.

For $f_P$ use nonnegative bounds on the first three Taylor coefficients along any complex unit input direction. The increment of a separation in that direction has norm at most $a=1$ for a star pair or $a=\sqrt2$ for a planet pair. Write $u=a I$. Differentiation of $R=(d\cdot d)^{-1/2}$ and $dR$ gives the following coefficient bounds at any point of the tube,

$$
 \mathcal I=I\left(1,nu,(1+3n^2)u^2/2\right),\quad
 \mathcal N=\left(n,(1+n^2)u,3n(1+n^2)u^2/2\right),\quad
 w=(1+s_m)(1.05+p,1,0).
$$

The last triple bounds each internal velocity. In the next formulas use coefficient convolution truncated at degree two, writing $I,n$ for the corresponding triples $\mathcal I,\mathcal N$. The weight on the star term is 1 and that on the pair envelope is $s_m$. The potential cap is $U=\sum \mathrm{weight}\, I$. For each term put $d_w=nw$, $b_w=26w^2+2d_w^2$ and $v_w=2(w+n d_w)d_w$. From the kernel, bounds on the velocity and acceleration increments before multiplying by the 1PN parameter are

$$
 V_P=w^3/2+\sum \mathrm{weight}\,I(26w+2n d_w)/4,\qquad
 A_P=\sum \mathrm{weight}\,I^2\big(n(b_w/4+2U)+v_w/2\big).
$$

The stellar terms have total mass weight $s_m$ at star separation and stellar speed at most $s_m w$ coefficientwise. Thus $b_j=j!\lambda(1+s_m)\sqrt{7(V_{P,j}^2+A_{P,j}^2)}$ suffices for the raw 1PN field and its first two derivatives. Polarization as below gives the mixed Hessian bound. All mass weights use upper endpoints. The three bounds are below $2.998\times10^{-6}$, $1.653\times10^{-5}$ and $1.310\times10^{-4}$.

For the Newtonian force $g(d)=d/(d\cdot d)^{3/2}$, the derivative norm at real $d=re$ is $2/r^3$. For a complex unit input $z=ae+w$ perpendicular decomposition gives

$$
 r^4D^2g[z,z]=(6a^2-3w\cdot w)e-6aw .
$$

The squared norm on the right is at most $36-27(1-|a|^2)^2$. Polarization by $z_1+z_2,z_1-z_2$ and the Hermitian parallelogram identity give a complex bilinear bound $6/r^4$ at the real center.

For the third derivative, decompose each unit input as $z_i=a_i e+w_i$. At the real center, the components of $r^5D^3g[z_1,z_2,z_3]$ are

$$
 \left(-24a_1a_2a_3+12\sum_{\rm cyc}a_i(w_j\cdot w_k)\right)e,\qquad
 12\sum_{\rm cyc}w_i a_j a_k-3\sum_{\rm cyc}w_i(w_j\cdot w_k).
$$

The radial component uses products with zero or two transverse factors, the transverse component those with one or three. The eight products of the lengths $|a_i|,\|w_i\|$ have squared sum $\prod_i(|a_i|^2+\|w_i\|^2)=1$. Applying Cauchy–Schwarz to each group bounds the squared output by $\max(24^2+3\cdot12^2,3\cdot12^2+9^2)=1008$.

Throughout the complex tube $D^3(R^3)$ and $D^4(R^3)$ are bounded by $(45n+105n^3)I^6$ and $(45+630n^2+945n^4)I^7$ respectively, by differentiation. For the fourth derivative of $dR^3$, use $\|d\|=\|dR\|/|R|$ before estimating the term containing $D^4(R^3)$. The result is $(225n+1050n^3+945n^5)I^6$. If the separation changes by at most $e_0$, integrating the derivative bounds along this complex displacement gives

$$
 \|D^2g(d+\Delta)-D^2g(d)\|\le
 e_0\left(\sqrt{1008}/r^5+e_0(225n+1050n^3+945n^5)I^6\right)=:\delta_2 .
$$

Assemble a nonnegative seven-by-seven matrix acting on the first direction's position-block norms. In row $i$ add the primary cap on its diagonal and each recoil cap times $m_j$ in column $j$. Add each pair cap times $m_j$ to both columns $i,j$, with a further $\sqrt2$ for a second input difference. The square root of the product of maximum row and column sums bounds the Euclidean operator norm. Denote the real-center acceleration derivative cap by $A$ and the complex Newtonian Hessian cap by $B_N$. The total Hessian cap is $B=B_N+b_2$. The first derivative and two-sided logarithmic norm are bounded by

$$
 L=\max(1,A)+pB_N+b_1,\qquad
 L_{\log}=(1+A)/2+pB_N+b_1 .
$$

Indeed the Newtonian Jacobian has off-diagonal blocks $I,Da$, so the Hermitian part at the real center has norm at most $(1+A)/2$. The variation of this matrix on the complex tube is bounded by $p B_N$. For field size use $F=F_{\rm real}+pL$.

For $B_N$ the matrix construction uses $6/r^4+\delta_2$ for each force. A second matrix applied to the differences alone uses $\delta_2$, including the same recoil and mutual terms and the same $\sqrt2$ for a second pair input. Denote its operator cap by $D_N$. The returned `excess` is $(D_N+b_2)/2$. For every real reference point $x$ and complex displacement $\|z\|\le p$ this gives

$$
 \|f(x+z)-f(x)-Df(x)z-\tfrac12 D^2 f_N(x)[z,z]\|
 \le \mathrm{excess}\,\|z\|^2 .
$$

This follows by integrating the Hessian difference against $1-t$ along $x+tz$, $0\le t\le1$. It permits evaluating the complete real-center Newtonian quadratic term body by body, including direct planetary forces and stellar recoil.

## Levels and signed correction

Let $G=(\operatorname{diag}(m)-mm^T/(1+s_m))\otimes I_3$. The raw Hamiltonian gradient is $(-G f_v,G f_q)$, and $J=\sum_i q_i\times(Gv)_i$. The mass matrix is positive and has norm at most $m_{\max}$. For the Hessian of $J$, the two cross terms together have norm at most $m_{\max}$ by Cauchy–Schwarz on the two input blocks. This also holds over complex vectors by the squared-minors identity. Thus $m_{\max}\sqrt{L^2+1}$ bounds the combined four-level Hessian.

The event is $C(a)\phi_t(x)$ on the already derotated endpoint, with $C$ clockwise. For $|a|,|t|,\|x-x_*\|\le\tau=10^{-6}$ the flow integral equation on $[0,1]$ with right-hand side $t f$ maps the entrance ball strictly into itself since $\tau(1+F)<p$. Its contraction factor is at most $\tau L<1$. Picard iteration gives holomorphic dependence, including through signed time zero. The first two fixed-time state variations are bounded by $E=1/(1-\tau L)$ and $\tau B E^3$ by variation of constants. Time differentiation gives the endpoint field, and the complex rotation and its first two derivatives cost at most $1/(1-\tau)$. With $S$ the state norm cap, the matrix

$$
 \frac1{1-\tau}
 \begin{pmatrix}\tau B E^3&LE&E\\ LE&LF&F\\ E&F&S\end{pmatrix}
$$

bounds the Hessian blocks in order $(x,t,a)$. Its maximum row sum gives the stated joint bilinear bound.
