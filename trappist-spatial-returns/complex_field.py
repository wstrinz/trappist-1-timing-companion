"""Euclidean holomorphic tube estimates for the E36 spatial correction."""
from fractions import Fraction as F
from field import archived_geometry, certify as real_certify, ceil, sqrt_hi, sqrt_lo


def field_on_disk(masses, lam, radius):
    """Majorize the full field on a large complex ball about any nominal point."""
    sm = sum(masses)
    terms = []
    for floor, increment, weight in [(F(".976"), F(1), F(1)), (F(".320"), sqrt_hi(F(2)), sm)]:
        relative = increment*radius/floor
        safe = 1-2*relative-relative**2
        assert safe > 0
        lower = sqrt_lo(safe)
        inv = ceil(1/(lower*floor))
        direction = ceil((1+relative)/lower)
        terms.append((inv,direction,weight))
    w = F("1.024") + (1+sm)*radius
    potential = sum(inv*weight for inv,_,weight in terms)
    acceleration = F(0)
    velocity_pn = w**3/2
    force_pn = F(0)
    for inv, n, weight in terms:
        dot = n*w
        cross = 26*w*w+2*dot*dot
        vector = 2*(w+n*dot)*dot
        acceleration += weight*inv**2*n
        velocity_pn += weight*inv*(26*w+2*n*dot)/4
        force_pn += weight*inv**2*(n*(cross/4+2*potential)+vector/2)
    # Subtracting the star contribution costs at most a factor 1+sm.
    newton = sqrt_hi(7*(w*w+acceleration**2))*(1+sm)
    pn = lam*sqrt_hi(7*(velocity_pn**2+force_pn**2))*(1+sm)
    return ceil(newton), ceil(pn)


def certify(pad=F("1e-5"),tau=F("1e-6")):
    """Bounds in Hermitian Euclidean norm, with complex multilinear derivatives."""
    assert F("1e-5") <= pad <= F("1e-4") and 0 < tau <= F("1e-5")
    nominal = real_certify(pad)
    masses, lam, _, _ = archived_geometry()
    # Two directions take derivatives. The last disk carries the offset.
    h, r = F(".0175"), F(".035")
    newton, pn = field_on_disk(masses,lam,2*h+r)
    ratio = pad/r
    assert 0 < ratio < 1
    tail_factor = ratio**2 / ((1-ratio)*h*h)
    # At a real point Newton's radial Hessian has complex norm <=6/d^4.
    # For other multilinear maps use expansion into real and imaginary parts.
    factor3 = sqrt_hi(F(8))
    pn2 = ceil(2*nominal["pn2"] + factor3*pad*nominal["pn3"] + pn*tail_factor)
    newton2 = ceil(nominal["second"]-nominal["pn2"]
                   + factor3*pad*(nominal["third"]-nominal["pn3"]) + newton*tail_factor)
    second = newton2+pn2
    first = ceil(nominal["first"] + pad*second)
    size = ceil(nominal["size"] + pad*first)
    state = nominal["state"]
    # Complex flow for signed time t, followed by the complex axial rotation.
    assert tau*(1+size) < pad and first*tau < 1
    growth = ceil(1/(1-first*tau))
    rot = ceil(1/(1-tau))
    blocks = [[tau*second*growth**3,first*growth,growth],
              [first*growth,first*size,size],
              [growth,size,state]]
    event2_blocks = [[ceil(rot*x) for x in row] for row in blocks]
    event2 = max(map(sum,event2_blocks))
    levels2 = ceil(max(masses)*sqrt_hi(first**2+1))
    assert size < F("2.98") and first < F("2.04") and second < F("6.30")
    assert levels2 < F(".000104") and event2 < F("12.9")
    return dict(pad=pad, size=size, state=state, first=first, second=second,
                log=ceil(nominal["log"]+pad*second), levels2=levels2, pn2=pn2,
                event2=event2, event2_blocks=event2_blocks, event_domain=tau,
                disk_size=newton+pn, hessian_tail=ceil((newton+pn)*tail_factor))


if __name__ == "__main__":
    for name, cap in certify().items():
        if isinstance(cap,F):
            print(name, float(cap))
