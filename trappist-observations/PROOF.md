# A finite-window timing theorem for the repeating family

## Statement and units

Use the conservative seven-planet ADM Hamiltonian through first post-Newtonian order in the [pinned field](../trappist-mass-continuation/pilot31.py). The potential includes the mutual interactions. Each parameter $s\in[-1,1]$ specifies one autonomous system. Its mass ratio for d is $0.000013073+10^{-8}s$. The other six ratios are 0.000045125, 0.000043311, 0.000023293, 0.000035082, 0.000044521 and 0.000010983 in b, c, e, f, g, h order. The fixed dimensionless coefficient is $\lambda=960682505569839/12500000000000000000000$. Write $\eta=\sqrt{\lambda}$ for the reciprocal speed of light. The raw state uses star-relative Cartesian positions $q_i$ and relative **momentum proxies** $v_i=p_i/m_i-p_0$. Here $G=m_0=1$ and total momentum is zero. Velocities come from Hamilton's equation.

The center at each mass is the **exact E36-connected relative periodic solution** of the [v2 certificate](../trappist-full-orbit/FULL-RANGE.md). Take its 36-dimensional [horizontal section](../trappist-spatial-range/SECTION.md) at the entrance, with its exact energy and three angular momentum constraints. Concretely, project orthogonally off their gradients and the time and axial rotation generators. Use any orthonormal basis of that space. Lift the closed free Euclidean ball of radius $1.03\,10^{-12}$ back to the exact level set by the local gradient correction. This includes 24 planar and 12 physical normal directions in arbitrary combination. The observer stays fixed in inertial coordinates. For the second orientation apply the involution $(q,v)\mapsto(Jq,-Jv)$, $J=\mathrm{diag}(1,-1,1)$, to the entire lifted set at time zero. Orthogonal equivariance and reversal of the even-in-momentum Hamiltonian conjugate this evolution to the negative-time first one.

Let $T$ be the reference return time in model units, $\Theta$ the **physical counterclockwise** advance in radians and $\gamma=\Theta/(2\pi)$. The numerical sign of $\Theta$ is negative. The closing map in v2 uses a clockwise rotation of the same signed angle. The unwrapped gains in turns per reference return are $G_i=W_i+\gamma$, $W=(24,15,9,6,4,3,2)$. The mass polynomial with the two exact phase coordinates restored encloses all 72 shooting states, $T$ and the extra angle to within $10^{-16}$ per component. In particular $150<T<151$.

The external observation model uses
$$
 n=(\sqrt{1-\nu^2}\cos 2\pi a,\sqrt{1-\nu^2}\sin 2\pi a,\nu),
 \qquad P=I-nn^\top,\qquad B=8000+S(\ell/T-\phi).
$$
$B$ is a BJD TDB label minus 2450000. Allow $|\nu|\le0.004$, any azimuth $a$ and phase $\phi$ in turns and $35\le S\le37$ days per reference return. Require the labeled transits to lie in $|t|\le18500$ model units from this section. Use one constant integer origin per planet, with no cycle slips. No light-curve fitting, time warp, arbitrary offsets per instrument or phase resets enter this model. The stellar coordinate origin at the section is the Newtonian mass barycenter. Use a star of radius 0.048 model units. A transit center is a front-side local minimum of apparent center separation inside that radius. A radius as large as 0.06 suffices for the sector exclusion. This is a timing observable. We impose no flux, duration or impact-parameter likelihood.

Given $S,T$, the time unit in seconds is $u=86400S/T$, length unit $c\eta u$, and implied stellar mass parameter $(c\eta)^3u$. Thus the scale represents a physical choice. [sector.py](checks/sector.py) records safe ranges using the [IAU nominal solar factors](https://arxiv.org/pdf/1510.07674) and [the SI value of c](https://ssd.jpl.nasa.gov/astro_par.html). The absolute propagation constant and clock zero are absorbed by $\phi$. This convention omits systemic acceleration, perspective variations, bending, Shapiro delay, finite photospheric emission effects, tides, spin terms, extra bodies, activity shifts and instrument systematics. “1PN” describes the dynamics. The optical prescription below is rectilinear.

### How large is this neighborhood?

The [unit check](checks/scales.py) uses the exact period polynomial and its uniform shooting error. Over this scale family, one unit of time is between 20095 and 21256 s, one length unit between $1.670$ and $1.767$ billion metres, and one proxy unit between 83110 and 83111 m/s. The implied stellar gravitational parameter is between 0.08692 and 0.09195 times the nominal solar value. The adopted 0.048 apparent radius is between 0.1152 and 0.1219 nominal solar radii. No stellar mass or radius datum is being fitted here.

For conversion of the free norm, let $D$ be the four level gradients and let $H$ be the upstream bound on $\|D^+\|$ times the joint level Hessian norm. Put $\rho=1.03\cdot10^{-12}$ and $\delta=10^{-24}$. The check gives $H(\rho+\delta)^2/2<\delta$ and $H(\rho+\delta)<1$. The [level correction](../trappist-spatial-range/SECTION.md#rotation-and-lift) is therefore bounded by $\delta$ via contraction. Multiplication of $\rho+\delta$ by the length and proxy scales bounds the two raw vector blocks by 1.82 mm and $8.561\cdot10^{-8}$ m/s respectively, at a **fixed** mass, orientation and scale. They are upper bounds for the initial perturbation in that frame. The ball is a joint Euclidean constraint, and a raw momentum proxy is not a coordinate velocity. The set of reference solutions itself varies much more across the mass and geometry ranges. [Exact bounds](results/scales.json)

## Exporting the spatial theorem to a fixed clock

The finite-time premises are the [uniform spatial proof](../trappist-spatial-range/PROOF.md), its [uniform real field estimates](../trappist-spatial-range/FIELD.md) and the v2 shooting proof. Their hashes are checked in [common.py](common.py). The archive supplies a replay of these premises from validated panel records. We use the local same-time estimates behind the spatial result. A distance to the orbit after independent phase optimization would give no such clock bound.

Here is the extension to **both** time directions in [bounds.py](bounds.py). Write $r=9.25\,10^{-8}$ in the invariant metric, $F$ for the corrected local return and $L=DF(0)$ for its isometric part. The degree-11 modified energy $E$ has distortion bound $\delta$ on the entire possible image radius $r_+$, where $r_+<9.334\,10^{-8}$. Put $H=r^2(1-\delta)>0$. For $\|x\|\le r$, the signed segment and image estimates give
$$
 \|F(x)-Lx\|\le \beta r^2,\quad \beta r<0.011,\quad
 |E(Fx)-E(x)|\le D,\qquad E(x)/H\ge\|x\|^2/r^2 .
$$
The energy floor also holds on the trial image. The absolute drift is a tail majorant. Starting anywhere in the stated lifted ball, $E_0/H+128D/H<0.92^2$. Induction therefore works forward. Backward, for any current $y$ of norm at most $0.92r$, the map
$$
 x\longmapsto L^{-1}\big(y-[F(x)-Lx]\big)
$$
takes the real closed $r$-ball strictly into itself. Brouwer gives a preimage there. Its energy obeys the same drift estimate, so its norm is again below $0.92r$. The signed flight from that preimage ends at the exact reconstructed successor. Uniqueness of the physical IVP identifies its rotated reverse with the actual past trajectory. This avoids assuming a backward theorem from reversibility alone.

Each of these 128 flights on either side has duration $T+t_j$ and rotation correction $a_j$ with $\sqrt{t_j^2+a_j^2}<3.710\,10^{-10}=w$ in model units and radians. They cover at least 19000 model units each way. For each flight the spatial proof bounds the raw separation in the entrance frame at equal local time, including any short extension past $T$, by $R_0<8.674\,10^{-8}$. Undoing all rotations and restoring absolute time costs at most
$$
 R_0+128w(\sup\|f\|+\sup\|x\|)<6.10\,10^{-7}<e=10^{-6}.
$$
This uses the cumulative **signed** rotations and elapsed times, with absolute values only at the last inequality. Thus at the same inertial time the trajectory and reference differ by at most $e$ in the full state. We use the looser $e$ below.

## Continuous reference bounds

[range_field.py](../trappist-spatial-range/range_field.py) proves the half-panel geometry by a real first-exit argument on both sides of each knot. [bounds.py](bounds.py) reruns that argument. Write $l\le r_i=|q_i|\le u$, $K=q_i\times q_i'$, with scalar planar cross product on the reference. The raw relative equations give $q_i''=-q_i/r_i^3+d_i$. A uniform bound $E_i$ on $d_i$ is the sum of direct perturbing accelerations, stellar recoil, the PN field correction and the derivative of the PN velocity correction times field size. Hence $|K'|\le uE_i$. Bound $K$ at the nearest knot with the velocity correction included and add that drift over $h=1.05$.

For $z=r_i-r_i(0)$ on such a half-panel, and $C=l^{-3}$,
$$
 z''+Cz=(K^2-r_i(0))/r_i^3+(C-r_i^{-3})z+\widehat q_i\cdot d_i .
$$
Use the knot bounds, the integrated torque bound and the existing bound on $|z|$ on the right. The cosine kernel for $z'$ has modulus at most one, also for the backward leg. This gives the recorded radial speed $b$. Consequently longitude is strictly increasing with $\omega\ge K_{\min}/u^2>0.077$ radian per unit and
$$
 |\theta''|\le E_i/l+2K_{\max} b/l^3=:M_i.
$$

For 64 closed parameter intervals evaluate every knot in Arb, including the shooting error. Subtract the straight winding $2\pi G_i k/72$ **before** taking a relative argument from the initial vector. The dot product is positive and the remaining angle has magnitude below 0.05 radian. Each true inter-knot increment lies in $(0,2.4)$ and the unwrapped increment proposed by the small residuals differs from its straight increment by at most 0.1. They agree modulo $2\pi$ and cannot differ by a full turn. The seam follows from the exact closing equation. Between knots add $M_i(2h)^2/8$ radians to the linear interpolation envelope. The result, in turns, is
$$
  \theta_i(t)/(2\pi)=\sigma \alpha_i+G_i t/T+\sigma b_i(\sigma t/T)
$$
with $\sigma=\pm1$, initial angle $\alpha_i$ in turns and $b_i$ a period-one residual in the recorded interval. This proves the winding for **all real times** on each exact reference and bounds it uniformly on every mass interval. No knot tape is interpreted as an enclosure between its endpoints.

## Moving star, fixed arrival and event sign

At the section take $X_0(0)=-\sum m_i q_i(0)/(1+\sum m_i)$. Continue it with its ADM coordinate velocity. If $w_i$ are the individual momentum proxies, $w_0=-\sum m_i v_i/(1+\sum m_i)$ and $w_i=w_0+v_i$. The velocity is
$$
 X_0'=w_0(1-\lambda |w_0|^2/2)
 -\frac{\lambda}{4}\sum_i \frac{m_i}{r_i}
 (12w_0-14w_i-2\widehat q_i(\widehat q_i\cdot w_i)).
$$
Use the field caps also for the nudged orbit. In differentiating this expression $|\widehat q_i'|\le1.052/0.984$ and the reciprocal radius changes at most by that relative rate. Integrate only the non-cancelling PN part of $X_0'+\sum m_i q_i'/(1+\sum m_i)$ and bound the remaining barycentric expression directly. This gives $|X_0|<0.00120$, $|X_0'|<0.000227$, $|X_0''|<0.000496$ over the entire window. Reserve space at both ends for light propagation.

For a planet emission time $t$ let $s_0$ be the stellar emission time at the same reduced arrival
$$
 \ell=t-\eta\, n\cdot X_i(t)=s_0-\eta\,n\cdot X_0(s_0),\qquad
 X_i=q_i+X_0,\qquad D=X_i(t)-X_0(s_0).
$$
Both arrival maps are strictly increasing. If $V,B_2$ bound $|X_i'|,|X_i''|$ and $v_0,b_0$ are the corresponding stellar caps, then
$$
 |t-s_0|\le \tau=\frac{\eta(u+e)}{1-\eta v_0},\quad
 |s_0'-1|\le z_1=\frac{\eta(V+v_0)}{1-\eta v_0},\quad
 |s_0''|\le z_2=\frac{\eta(B_2+b_0(1+z_1)^2)}{1-\eta v_0}.
$$
Use $|D''|\le B_2+b_0(1+z_1)^2+v_0z_2$. Relative to the exact planar reference at $t$ the displacement error is at most $p=e+\tau v_0$ and derivative error at most $v=2.1e+b_0\tau+z_1v_0$. The acceleration allowance $22e$ follows from the derivative and Hessian bounds $2.1,7$ and the field size bound 2.3.

Take sky axes along the increasing planar azimuth and the tilted vertical, and write $PD=(X,Y)$. Let $\delta$ be the signed reference longitude from the sightline modulo a full turn. Within $|\delta|\le c=0.075$,
$$
 X'\ge (K_{\min}/u)(1-c^2/2)-bc-v,\quad
 |Y|\le|\nu|u+p,\quad |Y'|\le|\nu|(b+c\sup|q_i'|)+v .
$$
Also $X$ differs from $r_i\sin\delta$ by at most $p$. The line-of-sight projection is positive throughout. For $g=XX'+YY'$ the derivative is bounded below by $X'^2-(|X|+|Y|)\sup|D''|$. The root interval is obtained by choosing $\alpha>0$ so that
$$
 [l\alpha(1-c^2/6)-p]\inf X'>\sup |Y|\,\sup|Y'|.
$$
Then $g$ has strict opposite signs at offsets $-\alpha,+\alpha$ and a unique zero inside. The same sign holds out to the sector edges. At this minimum $|X|\le\sup|Y|\,\sup|Y'|/\inf X'$. All impacts are below 0.02181 and $n\cdot D>0.9822$. Outside the two sectors of width $2c$ about the observer and anti-observer, $|X|>0.06$. The rear sector has the wrong sign of $n\cdot D$. Thus no further visible events can slip between these brackets.

The observable event function in arrival time is $g/\ell'$. At a root its derivative is $g'/(\ell')^2$. On the entire sector subtract a possible loss $|g|\eta B_2/(\inf\ell')^3$. The [extra check](checks/sector.py) gives a strictly positive lower bound 0.1633475 throughout. These are dimensionless derivatives. A change of time units rescales the slope by the inverse square of the time unit.


## Phase-free inequalities

The training and historical labels are pinned before evaluating the tests. Put $t_j=B_j-8000$, $r_j=B_j^{model}-B_j^{data}$ in days, and $n_j$ the assigned integer epoch. In a mass interval let $g_i\le G_i\le \bar g_i$ and let $\Delta b_i$ be the continuous residual range width. The total non-affine variation of the transit clock for any two events of planet $i$ is at most
$$
 w_i=37\left((\Delta b_i+2\alpha/(2\pi))/g_i+2d_i/150\right),
 \qquad d_i\ge \eta |n\cdot X_i|.
$$
The program uses planet-specific $\alpha$. This deliberately counts both endpoint delays in absolute value. Hence if two assigned dates differ by $D$ days, their cycle count by $N>0$ and the sum of both allowed errors is $R$ days,
$$
 (D-w_i-R)g_i/N\le S\le (D+w_i+R)\bar g_i/N .
$$
The lower bound remains valid for a nonpositive left numerator by positivity of $S$. Compare planets pairwise. [exclude.py](exclude.py) gives both a common maximum-error test and the factor needed to inflate all printed errors. The latter is a deterministic box calculation.

There is a separate RMS inequality using every training row. Within a planet center the epoch indices to $c_j=n_j-\bar n$ and use $Q=\sum c_j^2$. A clock variation of range $w_i$ contributes at most $w_i\sum|c_j|/2$ to the centered projection. Thus the positive part of either signed mismatch of $S Q/G_i$ with $\sum c_jt_j$, less that allowance and relaxed using the gain endpoints, gives a lower bound on $|\sum c_j r_j|$. Square and divide by $Q$. Sum over planets and minimize the convex piecewise quadratic exactly in $S$. Test every affine switching point and every interior quadratic minimum.

For the conjunction, use the last training b and h observations with tolerance $E$ days. Let $L$ denote their observed signed h-minus-b difference. The pair advances by 1006 and 81 cycles respectively. Its predicted JWST gap must lie in
$$
 L+S(81/G_h-1006/G_b)+[-1,1]\,(w_b+w_h+2E).
$$
This does not use the JWST absolute clock. We test the whole mass path, separately with and without the first b and the first and last c training constraints. The latter three extra constraints can only restrict which mass intervals remain. [anchors.py](anchors.py) also constructs explicit nonempty two-anchor examples at $s=0$ from training dates only. A joint implication conditioned on more anchors need not establish that those additional constraints are attainable.

## Common phase and integer aliases

[angles.py](angles.py) is an independent, stronger rational test that retains the common viewing geometry. Put $x=1/S$, $y=\gamma/S$, $\chi=\gamma\phi-a$. The scaled signed residual obeys
$$
 -G_i r_j/S=(W_i x+y)t_j-n_j+W_i\phi+\chi-k_i+c_i+e_j .
$$
Here $k_i$ is the constant integer origin for planet $i$. The midpoint $c_i$ and radius $R_i\ge |e_j|$ enclose the signed initial angle and periodic residual, the symmetric event-angle correction and the **positive** term $G_i\eta n\cdot X_i/T$. Positivity uses the stellar position cap and the front-side bound. Write $C_i=35\cdot86400/\bar g_i$, rounded down. The absolute left side is at most the absolute timing error in seconds divided by $C_i$.

To enumerate aliases, take within each planet the affine least-squares intercept weights $w_j$ at $B=8000$. Exactly $\sum w_j=1$ and $\sum w_j t_j=0$. The interval for $c_i-\sum w_j n_j+W_i\phi+\chi-k_i$ has zero center and radius at most
$$
 R_i\|w\|_1+\max\{\sqrt{157}\,R_\mathrm{rms}\|w\|_2,R_\mathrm{max}\|w\|_1\}/C_i
$$
if **either** error cutoff is met. The program uses cutoffs 2700 and 6300 seconds respectively. The two integer gauge shifts of $\phi,\chi$ let us take $k_b=0$ and $0\le k_c<9$. For each remaining $i$, use $f=(W_i-W_c)/9$ and subtract $f$ times the b row and $1-f$ times the c row to remove the two angle variables. Enumerate every integer in the resulting closed interval. This relaxation includes every physically realizable assignment.

For each survivor use integer weights $v_j$ whose sums against 1 and $W_i$ are exactly zero. Compute the lower bound
$$
 m=\sum_j v_j(c_i-n_j-k_i)-\sum_j |v_j|R_i+
 \min_{S,\gamma}\sum_j v_j(W_i+\gamma)t_j/S .
$$
The last minimum is at a corner of the rectangular outer box in $S,\gamma$. For $m>0$ the RMS error in seconds is at least $m/(\sqrt{157}\|v/C\|_2)$ and the maximum error at least $m/\|v/C\|_1$. The replay recomputes the aliases, both zero sums and every lower bound with integers and fractions. [The numerical search](checks/propose_dual.py) only proposes multipliers. Neither optimization tolerances nor floating-point optimality enter the inequalities. Cap each result by the cutoff used in enumeration.

## Explicit arrival brackets

[dense.py](dense.py) rebuilds a continuous time representation at $s=0$. It starts 144 independent signed legs at the 72 enclosed shooting knots, including the backward leg from the rotated terminal entrance. The change from raw proxies to individual proxies is linear with the exact masses. On each signed substep a rectangular tube contains the initial set and strictly contains the interval Picard image at full signed step. Convexity gives inclusion at every intermediate fraction. Pairwise distance checks guarantee smoothness. The interval recurrence encloses the Taylor polynomial at the start and the order-$n$ coefficient on the **whole tube**. Taylor's theorem therefore bounds the remainder for each real time fraction. Dyadic rounding, coefficient radii and the entire order-$n$ remainder are charged to each stored position polynomial. All adjoining faces are checked for overlap in a common frame. Face overlap is a diagnostic. The original shooting equations and the local IVP inclusions establish existence.

[roots.py](roots.py) selects a rational substep by reducing the signed normalized time modulo a period at the nearest knot. It explicitly rotates by the integer return count, and for the reflected orientation it evaluates the negative-time orbit before reflecting. Floating iterations only propose a rational center. At the proposed endpoints the interval dot product with the sightline is positive and the cross/dot angle has a certified strict margin beyond the signed event window. The common unwrapped cycle is checked from the continuous longitude bound. The two endpoints bound the entire argument by monotonicity and give one visible minimum. Errors in the planet distance for the light-time correction use the radial rate over this same bracket, the inclination, the angular offset at the true event, the inertial state error and the absolute star position. The time scale and offset enter last. The common offset cancels identically in the signed gap.

In the expanded test allow $|s|\le0.001$, $|\Delta S|\le0.001$ day per return, $|\Delta a|\le0.001$ turn and $|\Delta\phi|\le0.0005$ return. Compare the two exact reference solutions about their nearest knots. Enclose the coefficient variation of each knot and of $T,\Theta$ by absolute Horner sums. The Newtonian log bound on a 0.01 displacement tube is $(1+\|D_q f_N\|)/2$ for the acceleration block. Add as forcing twice the uniform pointwise PN correction and the explicit Newtonian mass change, bounded by $3|\Delta m_d|(l_{\min}^{-2}+d_{\min}^{-2})$. The nearest-knot time difference is at most $|\Delta T|/144$. The resulting first-exit bound is below 0.000360 in local position. Add its arcsine angular effect and the absolute number of turns times the closing-angle variation. Both apply to every point of the cell. The wide phase-free tests above have no dependence on this local perturbation argument.

All comparisons are conditional on the specified data labels and observable, on the finite time window, and on the pinned family and spatial theorems. They do not identify a unique planetary configuration from photometry.

