# GO 15304 · Local preregistration v1

**Question.** Does the pilot estimator recover a known center across the h74 gap as well as at the sampled h58 ingress? This is a prospective simulation on previously examined HST cadences. The local hash lock predates injections and has no external time attestation. Freeze all cells and thresholds below. Archive departures separately.

## Generate the trials

1. Verify the HST replay using CHECK.md. Use its h74.csv and h58.csv in recorded order, all 51 rows each. Use bjd_m2450000 as the geocentric BJD TDB midpoints and EXPTIME = 112.007996 s. Retain real gaps, orbit and sequence labels. No second barycentric correction. Use the seven distinct visit/center pairs in cadence.csv, in first occurrence order. They include both literature centers and the pilot center per visit plus the midpoint of the historical padded joint interval for h74. These are competing scenarios on the same photons.
2. Generate synthetic normalized white light, without adding a second transit to observed flux. Use the pilot geometry (circular, P = 18.7672745 d, a/R = 109, b = 0.448, radius ratio 0.059, quadratic limb coefficients 0.19 and 0.36). Use the independent disk integral in independent.py and 32-node Gauss–Legendre averaging over each integration, including the baseline. Check 64 nodes on the noiseless curves, stopping if any discrepancy exceeds 1 ppm.
3. Multiply the transit flux by 1 + 10⁻⁶ [200 x − A exp(−u/τ)], with x in units of 10,000 s from the arithmetic mean of all visit midpoints and u in seconds from the first exposure start of that HST orbit. Baseline R0 uses (A,τ) = (2000 ppm,300 s) throughout. R1 uses (12000 ppm,600 s) on orbit one and (2000 ppm,450 s) thereafter. These are stress assumptions motivated by the pilot ramp scale, not fitted detector parameters.
4. Add Gaussian noise after integration in two cases. W is independent with σ = 160 ppm. C has the same diagonal variance and within-orbit off-diagonal correlation 0.5 exp(−|Δt|/300 s), zero between orbits. Use the lower Cholesky factor in time order. For each cell (center index 0–6, ramp 0–1, noise 0–1), draw a 64 × 51 standard-normal matrix with NumPy 1.26.4 Generator(PCG64(SeedSequence([15304, center, ramp, noise]))). Pair all fits on each draw. Total 28 cells and 1,792 synthetic curves.

## Recover without passing the injected center

Search the full visit as in fit.py with the 15-subinterval batman template, relative loss scale [0.5,1.5], equal weights, free constant and linear visit trend, ≤8 s grid and refined minima. Use the earliest exact tie. Save disconnected modes. Compare four fixed combinations, 7,168 fits in total.

| Mask | Quadratic in elapsed orbit time | Exponential with profiled decay |
|---|---|---|
| P · drop orbit one and first two exposures per later orbit | **Primary**, 33 rows | 33 rows |
| K · drop first exposure per orbit only | 47 rows | 47 rows |

For exponentials profile 150, 300, 600 and 1200 s with a shared amplitude for later orbits and a separate amplitude for orbit one when present. Keep the same additive regression and elapsed time convention as fit.py. Save the entire ΔSSE ≤ 3.84 × minimum SSE / (N − number of linear baseline columns − 2) set, taking the lower envelope over decay choices. Evaluate membership at truth only after recovery. Record signed error, RMS, sampled contacts, full span, secondary modes, boundary hits and paired shifts. No winner selection.

## Decision rule

For each primary cell require absolute median signed error ≤60 s, at least 61/64 recoveries within ±300 s and at least 58/64 profile sets containing truth with span ≤600 s. Require the median absolute paired shift against **each** alternative ≤120 s per cell. Nonfinite, missing, time-endpoint or depth-bound fits count as failures and infinite absolute shifts. Any such primary fit also fails the cell’s median test. Require every cell at a visit to pass. Report raw counts per cell and the h58 comparison even if h74 fails. These are screening thresholds, not coverage guarantees.

A pass supports further read-level validation only. It cannot waive the original two-contact requirement, validate FLT extraction, or admit the pilot center into a dynamical fit. A failure identifies the cadence and nuisance assumptions that break recovery. Checkpoint each cell. Stop at the job cap and report incomplete cells without a pass.
