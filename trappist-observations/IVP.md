# Certifying a finite, non-repeating orbit

## Exact problem and scope

For each trial in [initial.py](validation/initial.py), the printed solution array in the locked fit is read as binary64 and converted **exactly** to dyadic rationals. Insert a zero third component after every pair. Entries 1–21 are star-relative positions and 22–42 are the raw momentum proxies of [PROOF.md](PROOF.md). Use the same seven nominal masses as the repeating proof, with $s=0$, and the same exact ADM coefficient $\lambda$. The star starts at the negative mass-weighted mean of the relative positions, with the denominator including the star. Its velocity is the ADM velocity. The observer is along positive $x$ for the nominal predictions.

The clock in BJD TDB minus 2450000 is $B=B_0+u\ell$. The epoch $B_0$ is the binary64 value from the solution, $u$ is its binary64 scale divided by the **exact constant coefficient of the v2 period polynomial**, and $\ell$ is the common retarded arrival time in dimensionless units. This is a definition of the new initial value problem. It requires no claim that a numerical optimizer found an exact minimizer, or that any digit beyond the prescribed dyadic data was inferred from observation. The numerical DOP853 orbit has no role in enclosing this flow.

The perturbation set is a closed Euclidean ball in **all 42 raw coordinates**, allowing out-of-plane perturbations and changes in the integrals. Its radius in each record is the smaller of the radii for the two directions. The clock and masses are fixed. The stellar initial data are reconstructed for every point. This differs from the 36-dimensional fixed-level section of the repeating theorem. The two radii cannot be compared directly. Each pair of native files supplies a basic radius from a constant bound at every knot and a larger radius via [bands.py](validation/bands.py). The latter also preserves the hypotheses of all the meridian, non-repetition and optical estimates below.

The full integrations cover $[-2400,13600]$ model units from the stated entrance. For every certified ball the conclusion concerns the unique collision-free trajectory over this interval, proximity to explicit piecewise polynomials throughout it, and the assigned visible transit minima. A separate test rules out an exact relative period at most 13600 in the positive direction. There is no assertion of all-time confinement or long-time instability.

## Local defects without endpoint interpolation

The interval kernel and spatial ADM graph are pinned. They use the raw relative proxies via a linear transformation to individual proxies and add stellar recoil in their derivatives. Setting the last input to 72 removes the division by 72 in the graph. The other parameter is $13073/10^9$. [hamiltonian.py](checks/hamiltonian.py) independently differentiates the scalar Hamiltonian in 48 absolute canonical coordinates at six states, compares with every entry of the spatial graph, and checks the star and total momentum. That test supplements the algebraic reduction.

Take signed $h=\pm 1/8$ and local time $0\le z\le 1$. [local.hpp](validation/local.hpp) uses the original 144-bit Arb recurrence to enclose a degree-32 polynomial $P$ defined by the exact formal Taylor recurrence at the exact current knot $c$. Thus $P(0)=c$. The new knot is the exact dyadic midpoint of the interval sum at 1. The code charges the Euclidean norm $e_0$ of the sum's radii. Nothing is assumed about the convergence of an infinite Taylor series.

For each scalar intermediate define the exact formal polynomial $p$ through degree $n=32$, its norm bound $S_p=\sum|p_i|$ and an error $E_p$ against the untruncated algebraic expression on the **entire real interval**. Products have a discarded tail bounded by
$$
 C(p,q)=\sum_{i=1}^n |p_i|\sum_{j=n+1-i}^n |q_j|.
$$
Input errors are zero. For addition or subtraction add the errors. For multiplication charge $C(p,q)+E_p(S_q+E_q)+E_q S_p$. For a reciprocal $r$ of $p$, use $(C(p,r)+E_p S_r)/b$, where $b$ is a strict lower bound on the modulus of the actual denominator. This follows from $1-pr$ with the coefficients through degree $n$ canceled. For a square root $r$ use $(C(r,r)+E_p)/b$, where $b$ bounds the positive polynomial $r$ from below. The actual radicand is checked positive. The sum of the true root and the positive polynomial is at least $b$. Every denominator is bounded over the full time segment. The code requires reserves of 0.001 and 0.01 on the respective tests.

The polynomial derivative agrees with the output of the recurrence through degree $n-1$. Consequently, for $f$ the physical-time vector field,
$$
 \|P'-hf(P)\|\le |h|\left(\sum_{i=1}^{42}(E_{f_i}+|p_{f_i,n}|)^2\right)^{1/2}=d_0.
$$
Primes in the local comparison refer to $z$. The whole-polynomial geometry test centers the constant and linear terms halfway along the step, charges the full remaining coefficients, uses difference polynomials for pair distances, and checks exact planarity. It gives $0.875<|q_i|<5.79$, pair distances greater than 0.225, proxy speeds below 1.24 and planar proxy angular momenta above 0.63. [initial.py](validation/initial.py) applies the analytic Newtonian and 1PN field majorants on the larger convex neighborhoods allowed by floors 0.87 and 0.22, ceiling 5.8 and proxy speed 1.25. On each such tube the field norm is below 5, first derivative below $L=3.12$, second derivative below $H=13$, relative speed below 1.26 and relative acceleration below 1.34. We use line segments in the tube about $P(z)$, so no global convexity of the collision-free domain is required.

## Variational residual

[tangent.hpp](validation/tangent.hpp) proposes a degree-16 matrix polynomial $Z$ in binary64 with $Z(0)=I$. Its actual stored coefficients define the polynomial. It bounds $\|Z'-hDf(P)Z\|\le d_1$ by evaluating the residual algebraically.

For each scalar graph entry retain a row polynomial for its derivative in the trial directions. Bound its norm by the sum $S$ of coefficient row 2-norms. An error $E$ bounds the difference from the true derivative of the scalar expression evaluated at $P$, acting on $Z$. Use the ordinary product rule, $\dot r=\dot p/(2r)$ for the positive square root using the checked reciprocal, and $\dot r=-r(r\dot p)$ for an inverse. Dots denote variation. Each scalar multiplier has an error $D$ including the scalar remainder, the discarded coefficients above degree $m=16$ and the conversion budget. Let $N$ bound both its actual value and the norm of its rounded polynomial. A scaled row product costs at most
$$
 C_{\mathrm{row}}+NE+DS+2^{-52}(2m+6)NS,
$$
where the spill is computed with absolute scalar coefficients times the corresponding row-norm suffix sums. Addition and subtraction include a separate rounding allowance. For the derivative recurrence include the final unmatched coefficient and $4\cdot 2^{-52}$ times the output row norm. Combine rows by squares, which bounds the operator norm by the Frobenius norm. The endpoint $A$ is the actual rounded sum of the rows at 1. Its difference from $Z(1)$ is bounded by $e_1$, using the explicit addition count and the coefficient suffix above order zero. The code checks that mixed vertical and planar blocks vanish in $A$.

Since $e^{L|h|}<1.5$ and $d_1<0.01$, Gronwall gives $\|Z\|\le1.52$ throughout. From a displaced entrance $c+v$ with $\|v\|\le\rho$, compare the actual trajectory with $P+Zv$. The residual of this trial is at most
$$
 d_0+d_1\rho+ |h|H (1.52\rho)^2/2 .
$$
The signed transition between knot errors is $v^+=Av+r$, with
$$
 \|r\|\le a+b\rho+3\rho^2,\qquad
 a=1.5d_0+e_0,\qquad b=1.5d_1+e_1.
$$
The same bound plus $1.52\rho$ bounds the true displacement from $P$ at every time. Each accepted record checks this is below $2\cdot10^{-10}$. All local estimates are valid up to a first exit from a tube of radius $10^{-9}$, and the strict inequality excludes such an exit. This supplies local continuation as well as the error estimate.

## Avoiding repeated multiplication by scalar norm bounds

Use the signed transition matrices. For each of the planar and normal blocks [green.hpp](validation/green.hpp) builds a symmetric majorant
$$
 C_0=256^2 I,\qquad C_{j+1}\succeq A_j C_j A_j^\top+I.
$$
The difference is positive semidefinite. Compute the product in Arb at 116 bits, mirror the midpoint of one triangle and add $1+d r_{\max}$ to each diagonal, rounding toward positive infinity. Here $d$ is the block dimension and $r_{\max}$ bounds the largest entry uncertainty, so the diagonal increment covers the spectral error. Let $G^2$ be the maximum trace over both blocks and all knots including zero. This bounds the squared norm of the map from the stacked vectors $(v_0/256,r_0,\ldots,r_{j-1})$ to $v_j$, by the controllability Gramian identity. The larger block trace suffices because the linear maps split orthogonally. The residual vectors may mix the blocks.

The reader checks, with fractions and outward integer square roots,
$$
 G^2\left[(r_{\rm in}/256)^2+
 \left(\sqrt{\sum a_j^2}+\rho\sqrt{\sum b_j^2}+3\sqrt{N}\rho^2\right)^2\right]<\rho^2 .
$$
This single condition at the chosen knot radius suffices by induction for every prefix in that direction. It includes the ball, the constant defect, the linear residual and the entire nonlinear term. A failed scalar margin in [verify.py](validation/verify.py) stops the verification. A floating plot or a numerical test of a nearby trajectory has no role in this inequality.

## Two refinements of the defect calculation

The stream marked S4 uses $|h|=1/4$. [quarter.py](validation/quarter.py) checks the original file digests and generates that variant in a temporary directory. Use $n=36$, $m=18$ for the cross-mesh example. For geometry on each of four equal subintervals center the degree-two part of a vector or difference polynomial at $\tau\in\{1/8,3/8,5/8,7/8\}$. The linear and quadratic coefficients cost $1/8$ and $1/4$ times their Euclidean norms. These factors bound $|z-\tau|$ and $|z^2-\tau^2|$ throughout the subinterval. Add the full remainder from degree three, conversion errors and the absolute rounding allowance. The defect and tangent checks still use the entire step. Here $e^{3.12/4}<2.2$, so replace 1.5 by 2.2, 1.52 by 2.23 and 3 by 18 in the transition and global bounds. Indeed $2.2(1+0.01)<2.23$ and $2.2\cdot13(2.23)^2/8<18$. The uniform knot radius is at most $8\cdot10^{-11}$. [The two mesh checks](checks/quarters.py) independently close these inequalities and compare all 67 arrivals over the first 160 units.

For either mesh, improve the entrance radius using earlier, smaller transition bounds. Put $D=10^{42}$ and $K=10^6$. Each consecutive group of up to 1000 steps ends at a native summary. Round its running high-water trace times $K$ up to the integer $M$, and the two running maxima of $a_j,b_j$ times $D$ up to integers $a,b$. The block maxima apply even at the block entrance. Initialize
$$
 U=\left\lceil (D r_{\rm in}/256)^2\right\rceil .
$$
At the block entrance and after each step take
$$
 v=1+\left\lfloor \sqrt{\left\lfloor MU/K\right\rfloor}\right\rfloor .
$$
The Gramian identity gives $\|v_j\|<v/D$ whenever $U/D^2$ bounds the squared norm of the stacked input and all previous residuals. Charge the next residual by the integer
$$
 R=a+\lceil v(b+Cv)/D\rceil,\qquad U\gets U+R^2 ,
$$
where $C=3$ for S2 or 18 for S4. This preserves the induction. Both $v$ and this upper bound for $R$ are nondecreasing. At the end of each group require $v/D\le10^{-10}$ and $(Zv+R)/D<2\cdot10^{-10}$ using $Z=1.52$ or 2.23 respectively. This checks every point of every substep, including the first one. Replay takes the proposed decimal radius from the record and checks each integer operation. Searching for that radius confers no optimality claim. A rejection at $10^{-10}$ in this calculation is a limit of these inequalities alone.

## Arithmetic contract

Use IEEE binary64 round-to-nearest, gradually underflowing, without reassociation, fast math or fused contractions. The driver checks the format and mode. Arb midpoints are exact dyadics, converted by nearest rounding when a binary64 proposal is needed. A finite Arb radius has at most 30 significand bits. The nonnegative arithmetic budgets use $1+2^{-37}$ and $10^{-135}$ as relative and absolute outward padding, with the negative sign on the relative padding for lower bounds. Between paddings the longest elementary positive accumulation has fewer than 256 operations, of relative error less than $3\cdot10^{-14}$ for normal results. Lost subnormals in a sum of 42 squares contribute less than $10^{-159}$ after a square root. Subtractions in denominator tests use already upper-bounded subtrahends. Position midpoint and angular momentum differences have separate absolute reserves of $10^{-12}$ and $10^{-11}$ at coefficient norm below 10.

For signed convolution rows the error is estimated **against the absolute sum of contributions**, never against the possibly canceled result. There are at most $2(m+1)$ products accumulated per coefficient. A multiplication and addition each cost at most $2^{-53}$ times their unrounded absolute operands or results plus a subnormal allowance. The factor $2^{-52}(2m+6)$ dominates the resulting geometric factors, including scalar signs and exact powers of two. The norm bounds use the triangle inequality over the scaled contributions. Signed recurrences setting the next coefficient also charge division by $k+1$ and multiplication by $h$. The terminal matrix is summed from high order down, so only one rounding need be charged against the identity term. The chronology prints 17 significant digits. The reader applies additional relative padding of $10^{-14}$ to the recorded positive summaries. Input checks and graph digests are mandatory.

## What a replay verifies

The native streams have a header with order, signed step and count, meridian records including simultaneous relative coordinates and proxies, running global bounds at the first step, every thousand steps and the last step, and final counts. The native run **is** the proof of the per-step inequalities. Reading an authenticated stream again checks its arithmetic implications and event dates. It does not rederive the individual per-step inequalities. To repeat those computations, regenerate the native streams in a disposable copy. The original endpoint-only orbit tapes cannot substitute for this stage.


## Non-repetition on the window

The test in [solve.cpp](validation/solve.cpp) excludes a relative return to the entrance under any common rotation. It is sufficient to separate a single mutual distance of two labeled planets from its entrance value. On each subinterval, compare the polynomial midpoint distance with its initial value. A length-$2d$ time interval costs $2.52d$ by the speed bound. Another $10^{-8}$ covers the entrance and midpoint position tubes and the floating evaluation. The polynomial coefficient norm per coordinate is below 10, the coefficient radii sum below $10^{-12}$, and Horner evaluation of at most degree 40 costs less than $10^{-11}$ per coordinate here. This includes rounding of the interpolated distance. Split unresolved intervals exactly in half, with a strict depth limit of 35.

For the first $1/8192$ model time on either side of zero, use the derivative of the half squared b–c distance. Its magnitude at zero is bounded below using exact dyadics, proxy conversion and the initial ball. Its variation costs at most $(4\cdot1.26^2+4\cdot5.8\cdot1.34)/8192$. The remaining initial margin exceeds 0.1. Together these tests include every nonzero instant in the window. Absence of a relative period up to the end of the window is a finite statement. A longer period, quasiperiodic behavior and chaotic behavior are not distinguished by this test.

## Counting and bracketing every adopted transit

The longitude in the central plane is strictly increasing even for a spatial perturbation. In fact the planar cross product of position and proxy remains above 0.629 and conversion to velocity costs at most $5.8(5\cdot10^{-6})$. Its rate is bounded above by $1.26/\sqrt{0.87^2-10^{-16}}$. Hence a step cannot contain two meridian passages. Every knot sign has a strict margin $|q_y|>4\cdot10^{-10}$ on the stored center, more than the knot error including conversion. A change of sign identifies a single passage. The horizontal branch is checked by the two $x$ values, the speed cap and the direction of traversal. The first label comes from the exact starting angle and the frozen integer origins. Count forward and backward separately. No near-date search assigns an event.

At each positive-$x$ passage the program proposes an interior dyadic fraction by bisection on the polynomial, then evaluates it in Arb. The absolute central $y$ is below $10^{-11}$. The log also records all seven $q_x$ and all seven raw $v_y$ at this time. All recorded coordinates and proxies at the proposed time $t$ differ from their physical values by less than $3\cdot10^{-10}$, using the trajectory bound, point radius, printing uncertainty of $10^{-13}$ model time, and field cap 5. In the formulas below use $x,v$ for the recorded planet position along the sightline and positive transverse proxy, and $x_*,v_*$ for the star's negative mass-weighted means.

Use the [retarded geometry](PROOF.md) with $D=q(t)+X_0(t)-X_0(s)$, $t-s=\eta D_x$ at exact edge-on orientation. [observer](validation/initial.py) proves uniform bounds for the absolute star and its derivatives including the ADM correction, and $\ell'>0.9996$. Let $Y,Z$ be the transverse components of $D$ and $g=YY'+ZZ'$ where primes now denote planet coordinate time. At $|q_y|\le 0.062$ in front, $Y'$ has a lower bound from
$$
 (0.629-0.062\cdot1.25)/5.8
$$
less the PN and stellar velocity errors. The absolute values of $Z,Z'$ are bounded by the vertical tube and the stellar corrections. Thus the sign of $g$ equals the sign of $Y$ when $|Y|>X_{\max}=\sup |Z|\,\sup |Z'|/\inf Y'$. Already $|q_y|\ge10^{-6}$ suffices in this band. In $|q_y|\le0.001$ the derivative in **arrival time** of $g/\ell'$ is strictly positive. The code includes the term proportional to $g\ell''$. Beyond 0.062 the transverse displacement alone precludes visibility. On the other meridian the star is in front of the planet. This establishes a unique visible minimum per front passage.

For the precise signed bracket set $D_0$ equal to the simultaneous coordinate uncertainty and $d$ to the cap on stellar displacement over a light leg. With stellar speed correction $j$, acceleration bound $b_0$, light-leg cap $\tau$ and $\mu=\sum m_i$,
$$
 \left|Y(t)-\eta x v_*\right|
 \le D_0+\tfrac12 b_0\tau^2+
 0.000278(D_0+d)|v_*|+\tau(j+\mu D_0).
$$
This uses the stellar proxy at the planet time, including the sign of $t-s$. The new center offset $c$ approximates $-\eta x v_*/v$ with a rational residual charged explicitly. Over the tested short interval $|Y'-v|<0.0002$. Thus an upper bound $E$ on $|Y(t+c)|$ is the preceding error plus $|\eta x v_*+vc|+0.0002|c|$. Require
$$
 w(v-0.0002)>E+X_{\max},\qquad |c|+w<0.00002.
$$
These are strict opposite signs at both endpoints. The saved event slope at the root uses $(\|PD'\|^2+PD\cdot PD'')/(\ell')^2$. The arrival bracket evaluates $t+c+[-w,w]-\eta (q_x+X_{0x})$ with all uncertainties. At $t$ the stellar position differs from $x_*$ by at most $\mu D_0+|t|(j+\mu\,5\cdot 10^{-6})$. Add speed times the short bracket length. The sign of the longitudinal delay matters at the tens-of-seconds scale.

[tilted.py](validation/tilted.py) keeps the same initial data, labels, clock and azimuth for $n=(\sqrt{1-\nu^2},0,\nu)$, $|\nu|\le0.006$. The sky coordinates are $Y=D_y$ and $Z=\sqrt{1-\nu^2}D_z-\nu D_x$. The normal acceleration vanishes on the central plane, so the physical normal component of $Df\,f$ costs at most $(13\cdot5+3.12^2)10^{-8}$ before the stellar and tilt terms. Bound $|Z|,|Z'|,|Z''|$ separately. For $0.0035\le |q_y|\le0.062$ the transverse term fixes the sign, and inside $0.0035$ the arrival derivative is greater than 0.0039. The same front passages label the tilted minima, with impact below 0.03758. The wider brackets use $Y'>v-0.013$ on a checked search interval of radius 0.009 and the full directional delay uncertainty. These bounds illustrate the additional effect of a common inclination. Individual planet inclinations, chord durations and stellar surface structure are outside this timing comparison.

## Independent checks and limitations

[checkstep.cpp](validation/checkstep.cpp) obtains a second interval enclosure of the first local state and tangent by Picard inclusion and order-32 Taylor remainder on sixteen subdivisions, using 224-bit arithmetic. It evaluates one in-plane direction, a normal direction and a mixed direction, at four time fractions on each of two signed steps. The same exact formal center polynomial is re-evaluated at 224 bits for this comparison because a 144-bit coefficient radius can exceed the actual truncation error. Its coefficients must overlap the production intervals. This cross-check uses the same ADM graph. The independent absolute Hamiltonian differentiation checks that graph separately.

The fixed relative orbit has a return derivative and a periodic reference on which the verified modified-energy construction depends. The new trajectories have neither a matching return at one reference period nor a certified invariant torus. The finite-time theorem uses no assumption on combinations of frequencies. Establishing a quasiperiodic torus would require a specified embedding, a validated defect and inverse with resonance and small-denominator control, including the normal directions. A unique finite IVP and small measurement residuals do not supply those hypotheses.


## Checking fresh trajectories on another mesh

For comparison on a regenerated trajectory, [recheck.py](validation/recheck.py) reads two complete signed streams, verifies the common initial ball and checks **all fourteen** printed simultaneous numbers at every meridian, including unused passages. The reference and the new streams may have different step sizes, numbers of knots and Taylor orders. They must have the same physical endpoints, entrance, integer origins and signed meridian counts. As with any native replay, use the exact specified starting file and retain the executable's input digest. An external chronology file is meaningful only as output of the verified source and inputs.

At a new passage the verified polynomial evaluation gives $|q_y|<9\cdot10^{-12}+10^{-13}+10^{-14}$. Here the last two terms allow for the Arb point radius and conversion to binary64. Each other reported value differs from the corresponding polynomial value by at most $10^{-13}+10^{-14}$. Use $10^{-15}$ model time as a printing allowance on the new proposal, since the step is dyadic, no larger than 1/4 and the fractional part is printed to 17 significant digits. Compute all differences below as exact fractions. Demand
$$
 |\Delta t|+10^{-15}<10^{-13},\qquad
 \max_{i=1,\ldots,14}|\Delta z_i|+10^{-13}+10^{-14}<10^{-11}.
$$
The time differences compare absolute model times reconstructed from the respective signed steps and fractions. They never require a shared knot. The fourteen entries are the longitudinal position and transverse proxy of each planet. The new flow itself must stay within $2\cdot10^{-10}$ of its own polynomial and its raw speed is at most 5. It follows that the **old** simultaneous values at the old times have errors below $2\cdot10^{-10}+10^{-11}+5\cdot10^{-13}$ against this validated flow. The same is true of the transiting planet's nominal zero transverse position. This is exactly the input bound for the original light-time and secant tests, so their downstream arithmetic can use the same meridian records. Differences at isolated times alone would prove nothing about the new flow between times. The new integration must pass the full defect, geometry, signed transport, first-exit, meridian sign and non-repetition tests itself.

For an additional radius require both variable inductions at their respective bounds. The smaller one is admissible for the whole trajectory. Optical bounds that only depend on the continuous tube and the predictor errors carry to this common ball. Derivative bounds also require the new variational test. For a change from flow bound $M$ to $M'$ and radius $r$ to $r'$, the bounds in seconds per unit initial variation scale by $M'/M$, and those on displacements from the center scale by $M'r'/(Mr)$. The code computes fresh constants on both balls. The traditional and the modified step schemes share their field implementation and parts of the proof code. The [inertial check](ABSOLUTE.md) addresses the separate issue of an independent dynamics implementation.

## Completed signed trajectories

The clocks here are exactly those of the three frozen inputs. The time window is $[-2400,13600]$ in model time. The original uniform knot test and the larger [blockwise test](validation/bands.py) both close in both time directions. The rightmost two columns are upper bounds on the possible perturbations to a single entry of the initial relative position and momentum proxy, after multiplying by the model units.

| Frozen trial | Uniform radius | Blockwise radius used | Position (m) | Proxy (m/s) |
|---|---:|---:|---:|---:|
| [One amplitude](results/bands-ray.json) | $1.118\cdot10^{-16}$ | $4.8422\cdot10^{-16}$ | $8.355\cdot10^{-7}$ | $4.025\cdot10^{-11}$ |
| [28 coordinates](results/bands-jac.json) | $1.121\cdot10^{-16}$ | $4.8511\cdot10^{-16}$ | $8.370\cdot10^{-7}$ | $4.032\cdot10^{-11}$ |
| [14 coordinates](results/bands-compact.json) | $1.121\cdot10^{-16}$ | $4.8536\cdot10^{-16}$ | $8.374\cdot10^{-7}$ | $4.034\cdot10^{-11}$ |

The 42-dimensional Euclidean radii are in dimensionless coordinates with no constraints on changing integrals. Each blockwise proof checks the same knot and continuous budgets used by the observation formulas. Consequently the same 225 date intervals apply to the enlarged balls. The minimum front coordinate across those dates exceeds 1.00002, the arrival slope exceeds 0.18507 and the total width of any edge-on bracket is below 0.000342 s.

| Forecast | Spitzer RMS (s) | New b/e RMS (s) | Ground RMS (s) | Historical signed h−b (s) |
|---|---:|---:|---:|---:|
| [One amplitude](results/comparison-ray.json) | [47.780379,47.780456] | [171.152842,171.153082] | [51.701231,51.701312] | [−1750.801985,−1750.801496] |
| [28 coordinates](results/comparison-jac.json) | [26.522698,26.522781] | [160.897488,160.897703] | [25.072861,25.072940] | [−1341.605536,−1341.605047] |
| [14 coordinates](results/comparison-compact.json) | [74.926574,74.926653] | [101.736630,101.736873] | [31.125678,31.125754] | [−1780.526415,−1780.525926] |

The largest edge-on Spitzer errors are enclosed respectively by [368.814766,368.814952], [99.283942,99.284153] and [349.693892,349.693992] s. Only the 28-coordinate fit meets five minutes on the entire training sample at this clock. All three meet it on the 53 b dates used for the [forecast comparison](PHASE-FORECAST.md).

**Numerical precision matters.** In order of the table, 18, 18 and 20 of the original 225 binary64 forecasts lie outside the very short edge-on intervals. The largest possible absolute differences from actual solutions in those intervals are bounded above by 0.000377, 0.000371 and 0.000386 s respectively. The fixed forecasts are numerical predictions. We use their original values for the registered comparison and derive the claims about exact dynamics directly from interval times. These discrepancies are small for the timing question. Rounding or enlarging intervals to include numerical estimates would obscure this check. See also the [independent integration in absolute coordinates](ABSOLUTE.md).


## Second joint integration

The second signed integration of [the joint entrance](joint/state.txt) has completed on $[-2400,10000]$ with steps $1/8$ instead of $1/4$. The [comparison record](results/joint-mesh.json) verifies 995 simultaneous meridians backward and 4155 forward. The largest absolute changes in time and in any of the fourteen stored coordinates are bounded by $6.675\cdot10^{-16}$ and $9\cdot10^{-16}$ in model units. The new trajectory closes at radius $8.7777\cdot10^{-16}$, over 2.54 times the earlier radius $3.44693\cdot10^{-16}$. In particular the [joint event and calibration tests](JOINT.md) extend to that larger raw ball by the preceding argument. We retain the first radius in the primary report, comparisons and supplement where declared in advance.

The new continuous flow derivative bounds are 149561 at the original radius and 395146 at the larger radius. Apply the conversion given above before carrying initial-condition sensitivity bounds to the new ball. The center estimates and the separate [independent inertial check](ABSOLUTE.md) are unchanged.

