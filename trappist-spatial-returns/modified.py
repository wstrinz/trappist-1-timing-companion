"""Validated finite-order modified energy with scalar majorants only.

Arguments and proof are given in MODIFIED.md. No high-order tensor is formed.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import isfinite

from flint import arb, ctx

import homological


def _round(value, *, up=True, bits=144):
    """Enclose a nonnegative rational by a dyadic of bounded precision."""
    if not value:
        return F(0)
    assert value > 0
    num, den = value.numerator, value.denominator
    shift = bits + den.bit_length() - num.bit_length()
    if shift >= 0:
        num <<= shift
    else:
        den <<= -shift
    k = (num + (den - 1 if up else 0)) // den
    return F(k, 1 << shift) if shift >= 0 else F(k << -shift)


@lru_cache(maxsize=1)
def _inverse_bounds():
    limits = homological.bounds()
    a, b = limits["angle_hi"], limits["angle_lo"]
    factors = [F(0), F(0)]
    with ctx.workprec(192):
        for k in range(2, 12):
            x = homological.rational((k + 1) * a / 2)
            assert 0 < x < arb.pi()
            factor = x / x.sin()
            upper = F(int((factor * 2**112).upper().ceil().unique_fmpz()), 2**112)
            assert homological.rational(upper) >= factor
            factors.append(upper)
    return a, b, factors


def _flow_remainder(z, k):
    """Degree k in the time-one flow of y' = sum_{2<=j<k} z[j] y**j."""
    # Apply (sum z[j] y**j) d/dy successively to y, including 1/n!.
    previous = [F(0), F(1)] + [F(0)] * (k - 1)
    total = F(0)
    for n in range(1, k):
        current = [F(0)] * (k + 1)
        for i in range(n, k):
            for j in range(2, min(k, k + 2 - i)):
                current[i + j - 1] += previous[i] * i * z[j] / n
        total += current[k]
        previous = current
    return total


def _poly(coeffs, t):
    x = 0
    for coeff in reversed(coeffs):
        x = x * t + coeff
    return x


def _powers(f, degree):
    """Prefixes and spill from multiplying two truncated positive series."""
    polys = []
    current = f
    for k in range(2, degree + 1):
        product = [F(0)] * (2 * degree + 1)
        for i in range(k - 1, degree + 1):
            for j in range(1, degree + 1):
                product[i+j] += current[i] * f[j]
        polys.append((current, product[degree+1:]))
        current = product[:degree+1]
    return polys


def _tail(t, tau, f, p, polys):
    """Majorant of energy drift divided by R² t^(degree+1), 0<=t<1."""
    tail = tau / (1 - t)
    f_all = _poly(f, t) + t**len(f) * tail
    previous = tail
    total = 0
    for k, (prefix, spill) in enumerate(polys, 2):
        previous = previous * f_all + _poly(prefix, t) * tail + _poly(spill, t)
        total += p[k] * previous
    return total


@dataclass
class Energy:
    radius: F
    tau: F
    f: list
    p: list
    z: list
    polys: list
    disks: tuple

    @property
    def degree(self):
        return len(self.p) - 1

    def distortion(self, r):
        assert r >= 0
        t = F(r) / self.radius
        return _round(t * _poly(self.p[3:], t))

    def drift(self, r):
        assert 0 <= r < self.radius
        t = F(r) / self.radius
        tail = _tail(t, self.tau, self.f, self.p, self.polys)
        return _round(self.radius**2 * t**(self.degree+1) * tail)

    def _barrier(self, outer):
        assert 0 < outer < self.radius
        t = outer / self.radius
        beta = min(b for r, b in self.disks if r >= outer)
        direct = outer * (1 + beta * outer)
        series = self.radius * (_poly(self.f, t) + self.tau*t**len(self.f)/(1-t))
        terminal = min(direct, series)
        outside = self.distortion(terminal)
        if outside >= 1:
            raise ValueError("Energy comparison fails at the outgoing radius")
        barrier = _round(outer**2 * (1 - outside), up=False)
        return terminal, outside, barrier

    def evaluate(self, start, outer, n):
        """A strict check below one proves all n returns in the outer ball."""
        start, outer = F(start), F(outer)
        assert 0 < start <= outer < self.radius and isinstance(n, int) and n > 0
        terminal, outside, barrier = self._barrier(outer)
        drift = self.drift(outer)
        ratio = _round(start**2 * (1 + self.distortion(start)) / barrier)
        power = self.degree - 1
        check = _round(ratio**power * (1 + F(power, 2) * n * drift / barrier)**2)
        return dict(start=start, outer=outer, degree=self.degree, returns=n,
                    outgoing=_round(terminal), distortion=outside, drift=drift,
                    energy_ratio=ratio, check=check)

    def optimize(self, n, max_outer=None):
        """Float proposals only. A final rational check certifies the result."""
        assert isinstance(n, int) and n > 0
        upper = self.radius * (1 - F(1, 2**36))
        if max_outer is not None:
            upper = min(upper, F(max_outer))
        assert upper > 0
        tau = float(self.tau)
        p, f = list(map(float, self.p)), list(map(float, self.f))
        disks = [(float(r/self.radius), float(b*self.radius)) for r, b in self.disks]
        polys = [(list(map(float, prefix)), list(map(float, spill)))
                 for prefix, spill in self.polys]
        power = self.degree - 1

        def proposal(t):
            beta = min(b for r, b in disks if r >= t)
            end = min(t * (1 + beta*t), _poly(f, t) + tau*t**len(f)/(1-t))
            comparison = 1 - end * _poly(p[3:], end)
            if comparison <= 0:
                return 0.
            loss = _tail(t, tau, f, p, polys) * t**power / comparison
            budget = t*t * comparison / (1 + .5*power*n*loss)**(2/power)
            lo, hi = 0., t
            for _ in range(45):
                mid = (lo+hi)/2
                if mid*mid * (1 + mid * _poly(p[3:], mid)) < budget:
                    lo = mid
                else:
                    hi = mid
            return lo

        # Find a bracket even if only a small part of the disk is usable.
        t = float(upper / self.radius)
        while t > 0 and not proposal(t):
            t /= 2
        assert t > 0
        lo, hi = 0., min(2*t, float(upper / self.radius))
        for _ in range(85):
            left, right = (2*lo+hi)/3, (lo+2*hi)/3
            if proposal(left) < proposal(right):
                lo = left
            else:
                hi = right
        outer = min(upper, self.radius * F((lo+hi)/2))
        assert isfinite(float(outer)) and outer > 0
        # On the chosen outer radius, bisect the exact initial energy test.
        _, _, barrier = self._barrier(outer)
        tail_factor = (1 + F(power, 2)*n*self.drift(outer)/barrier)**2
        lo, hi = F(0), outer
        for _ in range(72):
            mid = (lo+hi)/2
            ratio = _round(mid**2 * (1 + self.distortion(mid)) / barrier)
            if _round(ratio**power * tail_factor) < 1:
                lo = mid
            else:
                hi = mid
        # Reserve a small visible margin even in rounded decimal displays.
        start = _round(lo * F(9_999_999_999, 10_000_000_000), up=False, bits=60)
        result = self.evaluate(start, outer, n)
        assert result["check"] < 1
        return result


def energy(beta, radius, form_variation, degree=12, *, quadratic=None,
           cubic=None, disks=(), higher_parts=(), form_radius=None, form_derivative=None):
    """Build scalar majorants for a degree-3 through degree-12 energy.

    The analytic bounds beta and form_variation apply on closed complex
    disks along real G-unit directions. Inputs are unscaled except that
    the form must use the same global normalization as G. The optional
    (radius_i,beta_i) pairs are bounds for the same germ. Smaller disks
    supply Taylor coefficients even when they do not cover the outer ball.
    """
    if not __debug__:
        raise RuntimeError("Enable assertions for the modified energy check")
    a, b, inverse = _inverse_bounds()
    assert isinstance(degree, int) and 3 <= degree <= 12
    radius, beta, variation = map(F, (radius, beta, form_variation))
    form_radius = radius if form_radius is None else F(form_radius)
    assert radius > 0 and form_radius > 0 and beta >= 0 and variation >= 0
    disks = ((radius, beta),) + tuple((F(r), F(b)) for r, b in disks)
    assert all(r > 0 and b >= 0 for r, b in disks)
    # The tail uses only disks as large as R, so the same upper bound
    # applies to every degree j >= degree+1.
    tau = _round(min(b * radius * (radius/r)**(degree-1) for r, b in disks if r >= radius))
    f = [F(0), F(1)]
    for j in range(2, degree+1):
        f.append(_round(min(b * radius * (radius/r)**(j-2) for r, b in disks)))
    if higher_parts:
        # Each part is holomorphic and bounded by b*r^2 on its own disks.
        # Their sum agrees with the nonlinear map from degree three onward.
        for part in higher_parts:
            assert all(r>0 and b>=0 for r,b in part) and any(r>=radius for r,b in part)
        for j in range(3,degree+1):
            total=sum(min(b*radius*(radius/r)**(j-2) for r,b in part) for part in higher_parts)
            f[j]=min(f[j],_round(total))
        tail=sum(min(b*radius*(radius/r)**(degree-1) for r,b in part if r>=radius)
                 for part in higher_parts)
        tau=min(tau,_round(tail))
    if quadratic is not None:
        f[2] = min(f[2], _round(F(quadratic) * radius))
    if cubic is not None:
        f[3] = min(f[3], _round(F(cubic) * radius**2))
    omega = [1/b] + [_round(variation * (radius/form_radius)**k)
                     for k in range(1, degree-1)]
    if form_derivative is not None:
        omega[1] = min(omega[1], _round(F(form_derivative) * radius))
    z = [F(0), a]
    p = [F(0), F(0), F(1)]
    for k in range(2, degree):
        remainder = _flow_remainder(z, k)
        z.append(_round(inverse[k] * (f[k] + remainder)))
        p.append(_round(F(2, k+1) * sum(omega[j] * z[k-j] for j in range(k))))
    return Energy(radius, tau, f, p, z, _powers(f, degree), disks)


def _check_majorants():
    # The time-one map of y'=y² is y/(1-y). Every higher coefficient is one.
    for k in range(3, 12):
        assert _flow_remainder([F(0), F(0), F(1)] + [F(0)] * (k-3), k) == 1
    # Direct rational subtraction independently checks the positive-tail
    # recurrence for a nonconstant list of first coefficients.
    for m in range(3, 13):
        model = energy(10**9, F("1e-10"), F(".1"), degree=m, quadratic=10**8,
                       cubic=10**18, form_radius=F("1e-7"), form_derivative=2*10**7,
                       disks=[(F("5e-11"), 2*10**8), (F("2e-10"), 4*10**9)])
        assert F("0.01") <= model.f[2] < F("0.010001")
        assert F("0.01") <= model.f[3] < F("0.010001")
        assert F("0.4")/2**(m-1) <= model.tau < F("0.40001")/2**(m-1)
        t = F(1, 17)
        f = _poly(model.f, t) + model.tau * t**(m+1) / (1-t)
        exact = _poly(model.p, f)
        power = [F(1)] + [F(0)] * m
        for k in range(1, m+1):
            power = [sum((power[i-j]*model.f[j] for j in range(i+1)), F(0))
                     for i in range(m+1)]
            exact -= model.p[k] * _poly(power, t)
        tail = _tail(t, model.tau, model.f, model.p, model.polys)
        assert exact == t**(m+1) * tail
        result = model.optimize(10**6)
        assert result["check"] < 1
        assert model.evaluate(result["outer"], result["outer"], 10**6)["check"] >= 1
    print("Scalar modified-energy fixtures passed through degree 12.")


if __name__ == "__main__":
    _check_majorants()
