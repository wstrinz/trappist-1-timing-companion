# A continuous ephemeris over the whole d mass interval

The shooting proof encloses the states at 72 knots of a rotating solution. A time of minimum apparent separation can fall anywhere between the knots. This calculation gives a second way to get **continuous** enclosures and keeps the shared mass variable explicit. It is independent of the [nominal Taylor integrations](PROOF.md) between knots. Both start from the same validated periodic family.

**Result.** One table of bivariate polynomials gives the 28 raw planar components throughout a return for every $s\in[-1,1]$. Its largest proved Euclidean state error is **$2.9905137\cdot10^{-12}$**. The coefficients cover the planar reference solutions only. For spatial states we separately use the [signed, same-time comparison](PROOF.md) on the allowed number of flights. For the non-repeating solutions use the separate [initial value verification](IVP.md) throughout.

## Coordinates, step and initial bound

Let $T(s)$ be the model period of relative return and let $s$ parametrize $m_d/m_\star=0.000013073+10^{-8}s$. On panel $k=0,\ldots,71$ use $N=16$ steps indexed by $j=0,\ldots,N-1$. For $0\le t\le1$ the physical model time from the section is
$$
 T(s) \frac{Nk+j+t}{72N}.
$$
The state is in the panel's inertial frame with raw star-relative positions and momentum proxies. The [arithmetic graph](../trappist-full-orbit/adm-2.graph) generated from the [pinned equations](../trappist-mass-continuation/pilot31.py) accepts the two extra inputs $m_d/m_\star$ and $T/N$. It contains the factor $1/72$ and both momentum conversions, verified in [the graph check](checks/graphs.py). Thus its output is the derivative with respect to $t$.

Use signed integer coefficients in units $1/S$, $S=2^{56}$. Store every monomial $s^a t^b$ of total degree $d=a+b\le16$ in position $d(d+1)/2+a$ starting at zero. The binary record has 28 rows per step, 153 little-endian signed 64-bit coefficients per row. The uncompressed records are in panel, step and component order. The time-independent terms at the first step of **each** panel are the 13 supplied mass coefficients rounded to nearest, with both exact phase constraints enforced. Higher mass coefficients on that face are zero. This gives initial Euclidean error at most
$$
 E_0=6(10^{-16}+13/(2S)).
$$
The factor 6 exceeds $\sqrt{28}$. Within a panel the next initial coefficients are exactly the row sums over powers of time in the preceding step. There is no rounding of that sum. The original shooting theorem identifies the true solutions at contiguous panels. Rotation at the closing seam acts on the equation and all planar vector pairs.

For polynomial inputs only, allow an additional $2/S$ for the d mass ratio and $10/S$ for the scaled model time, uniformly over $s$. The [input reader](validation/surface.py) checks the degree, rounding sums, parameters, mesh, source digests and the shooting error contribution to $T/N$. Each non-dyadic graph constant is rounded with its own allowance of $1/S$.

## Checking the defect without relying on how the polynomial was obtained

For two variables in the indicated rectangle, a polynomial $p$ has absolute value at most its coefficient 1-norm $n(p)$. A pair $(p,r)$ encloses a function differing pointwise from $p$ by at most $r$. The checker evaluates the graph at the proposed polynomial state $P$. Input state remainders are zero because we are computing $f(P)$.

* For sums and differences, add the error radii.
* For products, group absolute coefficient sums $n_d$ by total degree. Form all retained product coefficients by exact convolution. Charge
$$
  n(p)r_q+n(q)r_p+r_pr_q+
  \sum_{d+e>16}n_d(p)n_e(q)
$$
  plus the sum of the absolute rounding discrepancies of the retained coefficients. Round this nonnegative bound upward.
* For each unary operation verify $\lambda=2p_{00}-n(p)-r_p>0$. A proposed reciprocal $w$ uses the checked defect of $pw-1$ including the input remainder, divided by $\lambda$. A proposed square root $w$ must have $\mu=2w_{00}-n(w)>0$. Divide the checked defect of $w^2-p$, including $r_p$, by $\mu+\sqrt{\lambda}$ using a downward integer square root. The recurrences that choose the proposals need no accuracy assumption.

In the [native verifier](validation/surface.cpp) both the polynomial norm plus radius in ticks and each stored coefficient are bounded in magnitude by $2^{63}-1$. In a product all retained partial sums, dropped terms and contributions from the radii taken in absolute value before rounding together cost at most $(2^{63}-1)^2$ in units of $1/S^2$. Coefficient rounding adds at most $153S$ in those units. The largest possible product in the integer square-root test is $(2^{63}-1)^2$. The unary coefficient recurrences check every partial norm before the next convolution and need at most one additional coefficient times $S$ in the numerator. Unary defect division uses at most four norm bounds times $S$ plus a rounding increment. These bounds fit signed 128-bit intermediates. The derivative and next-face sums use the same wide integers and are checked before narrowing. Replay needs no floating-point rounding assumptions for this calculation.

For output component $i$ let $R_i$ be the sum of the absolute coefficients of $\partial_tP_i-f_i(P)$ after truncation plus the graph remainder. The [ledger](results/surface.log.gz) retains every $R_i$ in ticks. The Euclidean residual bound $R$ uses the next integer after the square root of the sum of squares. These estimates apply simultaneously at **all** real parameter and time fractions. The maximum residual is $8.9512\cdot10^{-15}$.

## From local defect to a whole solution

The [real field bound](../trappist-spatial-range/FIELD.md) gives $\|Df\|_2<2.1$ in physical model time to distance $10^{-5}$ from the true trajectory. In local step time take $L=2.1\cdot151/(72N)$. While the trajectory and polynomial are within this distance,
$$
 \|X(t)-P(t)\|\ \le\ \exp(Lt)(E_j+tR).
$$
Use $1+L/(1-L/2)\ge\exp L$ for $0\le L<2$, from the exponential series. At each step round the resulting bound upward in units of $10^{-19}$. Every bound lies strictly within $10^{-5}$, so a first exit would contradict this same estimate. The maximum for the whole step is also the next entrance allowance. Start again from $E_0$ at each validated knot. [The resulting record](results/surface.json) contains every step bound.

The algorithm does not differentiate any unknown shooting or integration error. Where a velocity is needed, the residual controls the difference between the proposed derivative and the exact vector field at the proposed state. To compare with the true velocity, add the field derivative bound times the position-and-proxy error in the appropriate time units.


## Independent checks

The [Python implementation](checks/surface_test.py) enumerates every nonzero monomial product in three full graph evaluations, including the discarded terms. It obtains **exactly** the native integer allowances for all 84 components. Changing a first-degree time coefficient while preserving its entrance value makes the check fail. A separate control changes an entrance coefficient in a local copy and requires the native verifier to reject it.

All 72 sets of step faces agree coefficient by coefficient within each panel. At the 71 unrotated transitions the largest sum of absolute coefficient discrepancies in any component against the next knot polynomial is below $3.525\cdot10^{-15}$. We do not assume the approximate polynomials agree exactly across independently initialized panels.

The [second test](results/surface-test.json) uses the **full** prior signed continuous extensions at $s=0$. Each of 3,456 time intervals of that integration lies in one step of this table. Write its local fraction as $z$, so the step fraction is $(h\pm z)/3$ for the appropriate integer $h$. Compose the power polynomials explicitly by the binomial formula with common denominator $3^{16}2^{60}$. Rotate the last backward leg by the enclosed physical closing angle. Subtract the position polynomials and bound each difference by the sum of absolute coefficients in $z$. Over 48,384 component comparisons the largest center discrepancy is less than $1.921\cdot10^{-15}$. The two actual **error** allowances remain those of the separate interval proofs. This is a comparison throughout real intervals, including their interiors.

