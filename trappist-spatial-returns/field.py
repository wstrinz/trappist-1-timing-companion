"""Spatial ADM field, level and signed closing-event majorants at E36."""
import hashlib
import json
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("The spatial field replay requires Python assertions.")

ROOT = Path(__file__).resolve().parent.parent
FAMILY = ROOT / "trappist-full-orbit"
MODEL = ROOT / "trappist-mass-continuation"
E36 = "c1886cedc4da3f83126de6625e39d161af68df5528ce0e3e29c18f4053aefce9"
DOMAIN_INDEX = "2402981d8a5a6a89617f4f28d33c237aa7e4df7ba1668bc75d1fc5c46d349164"


def pinned(path, expected, raw=False):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Digest mismatch for {path}")
    return data if raw else json.loads(data)


def archived_geometry():
    score = pinned(FAMILY / "inputs/score36.json", E36)
    doc = pinned(FAMILY / "local-refined.json", DOMAIN_INDEX)
    assert score["all_72"] and score["reduced_contraction_pass"]
    assert doc["kernel_hash"] == score["source_sha256"]["pilot31.py"]
    pinned(MODEL / "pilot31.py", doc["kernel_hash"], raw=True)
    for name, pin in doc["program_hashes"].items():
        pinned(FAMILY / name, pin, raw=True)
    chart = pinned(MODEL / "inputs/chart35-proposal.json", score["chart"])
    center = pinned(MODEL / "inputs/center35-proposal.json", score["center"])
    assert len(doc["domain_hashes"]) == chart["panels"] == len(center["knots"]) == 72
    rho = F(score["rho"])
    assert rho == F("1e-12") and (F(center["time"]) + rho) / 144 < F("1.05")
    assert center["chart_hash"] == score["chart"]
    assert F(center["lambda_reference"]) == F(chart["lambda_reference"])
    for i, pin in enumerate(doc["domain_hashes"]):
        rec = pinned(FAMILY / "nominal-domains" / f"{i:02}.json", pin)
        assert rec["panel"] == i and rec["center"] == score["center"] and F(rec["radius"]) == rho
        assert F(rec["min_star"]) > F(".976") and F(rec["min_planet_pair"]) > F(".320")
        assert F(rec["max_w"]) < F("1.024") and F(rec["max_q"]) < F("5.394")
    masses = list(map(F, chart["masses"]))
    assert len(masses) == 7 and min(masses) > 0 and sum(masses) < F(1, 4000)
    return masses, F(chart["lambda_reference"]), center["knots"], rho


def ceil(x, scale=10**12):
    return F(-(-x * scale // 1), scale)


def sqrt_lo(x, scale=10**12):
    return F(isqrt(x * scale**2 // 1), scale)


def sqrt_hi(x, scale=10**12):
    return sqrt_lo(x, scale) + F(1, scale)


def norm2(x):
    return sqrt_hi(sum(v*v for v in x))


class Jet(tuple):
    """Nonnegative bounds on Taylor coefficients of orders zero through three."""

    def __new__(cls, *values):
        assert len(values) <= 4 and all(x >= 0 for x in values)
        return tuple.__new__(cls, tuple(map(F, values)) + (F(0),)*(4-len(values)))

    def __add__(self, other):
        if not isinstance(other, Jet):
            other = Jet(other)
        return Jet(*(a+b for a,b in zip(self, other)))

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(*(a*other for a in self))
        return Jet(*(sum(self[j]*other[k-j] for j in range(k+1)) for k in range(4)))

    __rmul__ = __mul__


def pn_bounds(masses, lam, star, pair, pad):
    """Return Euclidean derivative caps on the PN increment alone."""
    sm = sum(masses)
    drift = norm2(masses)/(1+sm)
    w = Jet(F("1.024")+(1+drift)*pad, 1+drift)
    # Both endpoint velocities, including the star, are majorized by w.
    assert sm < 1 and lam > 0
    potential = Jet()
    acc = Jet()
    vel = w*w*w*F(1,2)
    for distance, increment, weight in [(star, F(1), F(1)), (pair, sqrt_hi(F(2)), sm)]:
        alpha = increment/distance
        inv = Jet(*(alpha**k/distance for k in range(4)))
        potential += weight*inv
    for distance, increment, weight in [(star, F(1), F(1)), (pair, sqrt_hi(F(2)), sm)]:
        alpha = increment/distance
        inv = Jet(*(alpha**k/distance for k in range(4)))
        n = Jet(1, 2*alpha, 2*alpha**2, 2*alpha**3)
        dot = n*w
        b = 26*w*w+2*dot*dot
        vec = 2*(w+n*dot)*dot
        acc += weight*inv*inv*(n*(b*F(1,4) + 2*potential) + vec*F(1,2))
        vel += weight*inv*(26*w+2*n*dot)*F(1,4)
    # V_i - V_star and P_i - P_star. The star has only sm of pair weights
    # at star distance and w_star=-sum(m_i w_i), so sm times each cap works.
    return [ceil(lam*(1+sm)*factorial(k)*sqrt_hi(7*(acc[k]**2+vel[k]**2))) for k in range(4)]


def matrix_cap(rows):
    row = max(map(sum, rows))
    col = max(map(sum, zip(*rows)))
    return sqrt_hi(row*col)


def acceleration_caps(m, star, pair):
    """Newtonian acceleration, including star recoil, and its derivatives."""
    size = norm2([1/star[i]**2 + sum(m[j]/pair[i][j]**2 for j in range(7) if j != i)
                  + sum(m[j]/star[j]**2 for j in range(7)) for i in range(7)])
    result = [size]
    for order in range(1,4):
        row_bounds = []
        for i in range(7):
            row = [m[j]/star[j]**(order+2) for j in range(7)]
            row[i] += 1/star[i]**(order+2)
            for j in range(7):
                if i != j:
                    p = m[j]*sqrt_hi(F(2))**(order-1)/pair[i][j]**(order+2)
                    row[i] += p
                    row[j] += p
            row_bounds.append(row)
        result.append(factorial(order+1)*matrix_cap(row_bounds))
    return result


def radial_geometry(m, knots, rho, pn, pad):
    """Bound individual radii on each half panel from its nearest knot."""
    h = F("1.05")
    sm = sum(m)
    speed = (1+sm)*F("1.024") + pn[0]
    acc = F(1)/F(".976")**2 + sm/F(".320")**2 + sm/F(".976")**2
    size = sqrt_hi(7*(speed**2+acc**2)) + pn[0]
    shape = [[] for _ in m]
    for row in knots:
        assert len(row) == 28
        for i in range(7):
            x,y,u,v = (F(row[2*i+j]) for j in (0,1,14,15))
            r = sqrt_lo(x*x+y*y) - 2*rho
            R = sqrt_hi(x*x+y*y) + 2*rho
            assert 0 < r <= R < F("5.394") and u*u+v*v < 2
            e = 2*rho*R + R*pn[0] + 2*rho*2
            radial = ceil((abs(x*u+y*v)+e)/r)
            ell = abs(x*v-y*u)
            assert ell > e
            low, high = (ell-e)**2,(ell+e)**2
            mismatch = ceil(max(abs(low-R),abs(high-r)))
            shape[i].append((r,R,radial,ceil(ell+e),mismatch))
    lower = [F(".976")]*7
    upper = [F("5.394")]*7
    for _ in range(4):
        pair = [[max(F(".320"), lower[j]-upper[i], lower[i]-upper[j]) for j in range(7)] for i in range(7)]
        for i in range(7):
            perturb = sum(m[j]/pair[i][j]**2 for j in range(7) if i != j)
            perturb += sum(m[j]/lower[j]**2 for j in range(7))
            perturb += pn[0]+pn[1]*size
            delta = upper[i]*perturb*h
            C = 1/lower[i]**3
            assert C*h*h < 2
            ranges = []
            for r,R,radial,l,mismatch in shape[i]:
                D = (mismatch+delta*(2*l+delta))*C + perturb
                d = ceil((h*radial+h*h*D/2)/(1-C*h*h/2))
                ranges.append((r-d,R+d))
            lower[i] = max(lower[i], min(t[0] for t in ranges))
            upper[i] = min(upper[i], max(t[1] for t in ranges))
            assert lower[i] <= upper[i]
    star = [r-pad for r in lower]
    pair = [[max(F(".320"), lower[j]-upper[i], lower[i]-upper[j]) - sqrt_hi(F(2))*pad
             for j in range(7)] for i in range(7)]
    return star, pair, [r+pad for r in upper]


def event_bounds(size, state, first, second, third, pad):
    duration = F("1e-6")
    assert duration*(1+size) < pad and first*duration < 1
    E = ceil(1/(1-first*duration))
    V = ceil(duration*second*E**3)
    W = ceil(duration*E*(third*E**3+3*second*V*E))
    # Row / column order: endpoint, signed time, clockwise angle.
    d2 = [[V, first*E, E], [first*E, first*size, size], [E, size, state]]
    d3 = [W, second*E**2+first*V, V, (second*size+first**2)*E,
          first*E, E, second*size**2+first**2*size, first*size, size, state]
    multiplicities = [1,3,3,3,6,3,1,3,3,1]
    return dict(event_domain=duration, event1=norm2([E,size,state]),
                event2=max(map(sum,d2)), event2_blocks=d2,
                event3=sqrt_hi(sum(n*b**2 for n,b in zip(multiplicities,d3))), event3_blocks=d3)


def certify(pad=F(".005")):
    m, lam, knots, rho = archived_geometry()
    pad = F(pad)
    assert F(".00001") <= pad <= F(".005")
    pn = pn_bounds(m,lam,F(".976")-pad,F(".320")-sqrt_hi(F(2))*pad,pad)
    star, pair, outer = radial_geometry(m,knots,rho,pn,pad)
    newton = acceleration_caps(m,star,pair)
    velocity = (1+sum(m))*F("1.024") + pad
    size = sqrt_hi(7*velocity**2+newton[0]**2) + pn[0]
    state = sqrt_hi(sum(d*d for d in outer) + 7*velocity**2)
    first = max(F(1),newton[1]) + pn[1]
    logarithmic = (1+newton[1])/2 + pn[1]
    second = newton[2]+pn[2]
    third = newton[3]+pn[3]
    result = dict(pad=pad, size=size, first=first, log=logarithmic, second=second, third=third,
                  levels2=max(m)*sqrt_hi(first**2+1), levels3=max(m)*second,
                  energy2=max(m)*first, angular2=max(m), state=state,
                  star=star,pair=pair,outer=outer,masses=m,
                  pn0=pn[0],pn1=pn[1],pn2=pn[2],pn3=pn[3])
    result.update(event_bounds(size,state,first,second,third,pad))
    return result


if __name__ == "__main__":
    for name, cap in certify().items():
        if isinstance(cap,F):
            print(name, float(cap))
        elif isinstance(cap[0],F):
            print(name, list(map(float,cap)))
