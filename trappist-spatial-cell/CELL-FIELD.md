# Field, levels and signed event on the closed mass cell

Run `python -B cell_field.py` for rounded diagnostics. The proof uses rational values from `cell_field.certify()` and outward integer square roots. For every real $s\in[0,1/3]$, set $m_d/m_\star=0.000013073+10^{-8}s$. All bounds use dimensionless raw Euclidean coordinates, with Hermitian norms on their complex extensions. Derivatives are in the state and event variables at fixed mass. Mass ranges over the whole cell.

| Quantity | Uniform upper bound |
|---|---:|
| Field norm $F$ | 2.284649 |
| Field derivative $L$ | 2.098150 |
| Two-sided logarithmic norm | 1.549147 |
| Field Hessian $B$ | 6.443449 |
| Combined Hessian of $(H,J_x,J_y,J_z)$ | 0.000104883 |
| Joint Hessian of the signed event | 12.001928 |

The field and level bounds hold on a **complex Euclidean ball of radius $10^{-5}$** about every point of every reference orbit in the cell. For the event each of the derotated endpoint displacement, time correction and rotation correction may have norm at most $10^{-6}$. The event derivative norms use the joint Euclidean domain.

## Inherited reference and real-time geometry

The replay pins the [full-range certificate](../trappist-full-orbit/full-range-certificate.json), its [shooting polynomial](../trappist-full-orbit/family-polynomial.json), the [model chart](../trappist-mass-continuation/inputs/chart35-proposal.json) and the [ADM kernel](../trappist-mass-continuation/pilot31.py). The inherited premise is the full-orbit contraction on the closed cell, with the two entrance phases imposed exactly. The checker identifies the polynomial, mass, chart and cell, checks $Y<(1-q)10^{-16}$, and uses $10^{-16}$ as the componentwise uncertainty of the exact knots and period. The family polynomial supplies a uniform $150<T<151$. Every real time on one of the 72 panels therefore lies within $h=1.05$ of a knot. The final knot in forward physical coordinates is the entrance up to axial rotation. All the scalar knot bounds used here are invariant under this rotation.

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

For each planar knot vector use $x+t v+\Delta$, where $t=3s\in[0,1]$. The first two polynomial coefficients give $x,v$ after rescaling. The remaining absolute coefficient sums in each component, weighted by $3^{-k}$ at degree $k$, plus the shooting uncertainty give a Euclidean error bound. For the physical velocity $q_i'$ add $\|f_P\|$ to the proxy error. For dot and planar cross products the checker combines the signed constant and linear terms before bounding the quadratic and error terms by their norms. It computes all 504 initial radius, radial-speed, angular-momentum and proxy-speed enclosures.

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

The script verifies every denominator is positive. Each initial radial interval expanded by $Z$ stays strictly inside the proposed interval, and both the initial and propagated proxy speeds satisfy their caps. The smallest margin among the expanded radius and propagated speed checks exceeds 0.00953. This excludes a first exit and proves the envelopes on both halves of every panel.

## Complex field bounds

Let $p=10^{-5}$. On a complex ball of radius $b$ about any real point of the above set, a star separation changes by at most $b$ and a pair separation by at most $\sqrt2 b$. For real separation length at least $d$ and increment at most $e$, put $\alpha=e/d$ and $g=\sqrt{1-2\alpha-\alpha^2}$. The real part of the bilinear squared distance is at least $d^2 g^2>0$. The principal branch is holomorphic, with inverse-distance bound $I=1/(dg)$ and direction norm bound $n=(1+\alpha)/g$. The checker verifies this even for $b=p+0.05$.

For $f_P$ take that larger ball and bound each internal speed by $w=(1+s_m)(1.05+b)$. Use the star and pair $(I,n)$ bounds with respective weights 1 and $s_m$. The potential cap is $U=\sum \mathrm{weight}\, I$. For each term put $d_w=nw$, $b_w=26w^2+2d_w^2$ and $v_w=2(w+n d_w)d_w$. From the kernel, bounds on the velocity and acceleration increments before multiplying by the 1PN parameter are

$$
 V_P=w^3/2+\sum \mathrm{weight}\,I(26w+2n d_w)/4,\qquad
 A_P=\sum \mathrm{weight}\,I^2\big(n(b_w/4+2U)+v_w/2\big).
$$

The stellar terms have total mass weight $s_m$ at star separation and stellar speed at most $s_m w$. Thus $M_P=\lambda(1+s_m)\sqrt{7(V_P^2+A_P^2)}$ suffices for the raw 1PN field. Cauchy's estimates along one complex unit direction of radius 0.05, or two independent unit directions of radius 0.025 each, give $b_0=M_P$, $b_1=M_P/0.05$, $b_2=M_P/0.025^2$ on the $p$-tube. All mass weights use upper endpoints.

For the Newtonian force $g(d)=d/(d\cdot d)^{3/2}$, the derivative norm at real $d=re$ is $2/r^3$. For a complex unit input $z=ae+w$ perpendicular decomposition gives

$$
 r^4D^2g[z,z]=(6a^2-3w\cdot w)e-6aw .
$$

The squared norm on the right is at most $36-27(1-|a|^2)^2$. Polarization by $z_1+z_2,z_1-z_2$ and the Hermitian parallelogram identity give a complex bilinear bound $6/r^4$ at the real center. To move off center, differentiating $g$ three times gives a bound $(9+90n^2+105n^4)I^5$. In detail, with $R=(d\cdot d)^{-1/2}$, $D^2(R^3)$ costs $(3+15n^2)I^5$ and $D^3(R^3)$ costs $(45n+105n^3)I^6$. Apply the product rule to $dR^3$, using $\|d\|= \|dR\|/|R|$ before estimating the last term. Multiplication by the separation increment and addition to $6/r^4$ give the Hessian cap throughout the complex tube.

Assemble a nonnegative seven-by-seven matrix acting on the first direction's position-block norms. In row $i$ add the primary cap on its diagonal and each recoil cap times $m_j$ in column $j$. Add each pair cap times $m_j$ to both columns $i,j$, with a further $\sqrt2$ for a second input difference. The square root of the product of maximum row and column sums bounds the Euclidean operator norm. Denote the real-center acceleration derivative cap by $A$ and the complex Newtonian Hessian cap by $B_N$. The total Hessian cap is $B=B_N+b_2$. The first derivative and two-sided logarithmic norm are bounded by

$$
 L=\max(1,A)+pB_N+b_1,\qquad
 L_{\log}=(1+A)/2+pB_N+b_1 .
$$

Indeed the Newtonian Jacobian has off-diagonal blocks $I,Da$, so the Hermitian part at the real center has norm at most $(1+A)/2$. The variation of this matrix on the complex tube is bounded by $p B_N$. For field size use $F=F_{\rm real}+pL$.

## Levels and signed correction

Let $G=(\operatorname{diag}(m)-mm^T/(1+s_m))\otimes I_3$. The raw Hamiltonian gradient is $(-G f_v,G f_q)$, and $J=\sum_i q_i\times(Gv)_i$. The mass matrix is positive and has norm at most $m_{\max}$. For the Hessian of $J$, the two cross terms together have norm at most $m_{\max}$ by Cauchy–Schwarz on the two input blocks. This also holds over complex vectors by the squared-minors identity. Thus $m_{\max}\sqrt{L^2+1}$ bounds the combined four-level Hessian.

The event is $C(a)\phi_t(x)$ on the already derotated endpoint, with $C$ clockwise. For $|a|,|t|,\|x-x_*\|\le\tau=10^{-6}$ the flow integral equation on $[0,1]$ with right-hand side $t f$ maps the entrance ball strictly into itself since $\tau(1+F)<p$. Its contraction factor is at most $\tau L<1$. Picard iteration gives holomorphic dependence, including through signed time zero. The first two fixed-time state variations are bounded by $E=1/(1-\tau L)$ and $\tau B E^3$ by variation of constants. Time differentiation gives the endpoint field, and the complex rotation and its first two derivatives cost at most $1/(1-\tau)$. With $S$ the state norm cap, the matrix

$$
 \frac1{1-\tau}
 \begin{pmatrix}\tau B E^3&LE&E\\ LE&LF&F\\ E&F&S\end{pmatrix}
$$

bounds the Hessian blocks in order $(x,t,a)$. Its maximum row sum gives the stated joint bilinear bound.
