"""Uniform real geometry and holomorphic ADM estimates on -1 <= s <= 1."""
from fractions import Fraction as F
import hashlib
import json
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions to verify the field estimates")

WORK = Path(__file__).resolve().parent.parent
FAMILY = WORK / "trappist-full-orbit"
MODEL = WORK / "trappist-mass-continuation"
PINS = {
    "full-range-certificate.json": "b24ffcde6bfff2e3e9c1994adcf59cc3e11c67b3d0dc47a8dce32a9c42102a5d",
    "family-polynomial.json": "144aebf0506d1746f4fae324498b803774052ab38916bf235df119292c00a769",
    "chart35-proposal.json": "7def8e4620d9f1d2217f00c9c845b349dd25e45b8b9052b52a4da9a0f4658d16",
    "pilot31.py": "0f57a512e41de41c3ea31e304d39f5b06653de54bd84bd7b8392fb1f635f04e3",
}


def pinned(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != PINS[path.name]:
        raise ValueError(f"Changed spatial field input: {path.name}")
    if path.suffix == ".json":
        return json.loads(data)


def family_inputs():
    proof = pinned(FAMILY / "full-range-certificate.json")
    poly = pinned(FAMILY / "family-polynomial.json")
    chart = pinned(MODEL / "inputs/chart35-proposal.json")
    pinned(MODEL / "pilot31.py")
    assert proof["polynomial"] == PINS["family-polynomial.json"] and proof["chart"] == PINS["chart35-proposal.json"]
    assert chart["masses"] == proof["reference_masses"] and chart["lambda_reference"] == proof["adm_lambda"]
    assert proof["panels"] == chart["panels"] == 72 and F(poly["parameter_size"]) == F("1e-8")
    radius = F(proof["radius"])
    assert radius == F("1e-16")
    edges = list(map(F,proof["normalized_edges"]))
    assert edges[0] == -1 and edges[-1] == 1 and len(edges) == len(proof["cells"])+1
    for left,right,cell in zip(edges[:-1],edges[1:],proof["cells"],strict=True):
        assert left < right and list(map(F,cell["interval"])) == [left,right]
        assert 0 <= F(cell["q"]) < 1 and 0 <= F(cell["Y"]) < (1-F(cell["q"]))*radius
    masses = list(map(F,chart["masses"]))
    assert masses[2] == F(".000013073") and len(masses) == 7 and min(masses)>0
    assert list(map(F,proof["mass_interval"])) == [masses[2]-F("1e-8"),masses[2]+F("1e-8")]
    masses[2] += F("1e-8")
    assert sum(masses) < F(1,4000)
    coefficients = poly["coefficients"]
    assert len(coefficients) == 13 and all(len(row) == 72*28+2 for row in coefficients)
    assert poly["exact_phase"] == {"1":"0","5":chart["phase_y_d"]}
    for j,value in poly["exact_phase"].items():
        assert all(F(row[int(j)]) == 0 for row in coefficients[1:])
        coefficients[0][int(j)] = value
    time_tail = radius + sum(abs(F(row[-2])) for row in coefficients[1:])
    assert F(coefficients[0][-2])-time_tail > 150 and F(coefficients[0][-2])+time_tail < 151
    return masses, F(chart["lambda_reference"]), coefficients, radius


SCALE = 10**12


def ceil(x):
    return F(-(-x*SCALE // 1),SCALE)


def sqrt_lo(x):
    return F(isqrt(x*SCALE**2 // 1),SCALE)


def sqrt_hi(x):
    return sqrt_lo(x)+F(1,SCALE)


def norm(xs):
    return sqrt_hi(sum(x*x for x in xs))


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]


def knot_vector(rows,j,radius):
    """Constant and linear vectors in s, with a Euclidean remainder."""
    base = [F(v) for v in rows[0][j:j+2]]
    linear = [F(v) for v in rows[1][j:j+2]]
    error = norm([radius + sum(abs(F(row[q])) for row in rows[2:])
                  for q in (j,j+1)])
    return base,linear,error


def product_bound(op,left,right):
    x,u,ex = left
    y,v,ey = right
    a = op(x,y)
    b = op(x,v)+op(u,y)
    tail = abs(op(u,v)) + (norm(x)+norm(u))*ey + (norm(y)+norm(v)+ey)*ex
    return -ceil(-a+abs(b)+tail),ceil(a+abs(b)+tail)


def separation(distance, step):
    alpha = step/distance
    safe = 1-2*alpha-alpha**2
    assert safe > 0
    root = sqrt_lo(safe)
    return ceil(1/(distance*root)),ceil((1+alpha)/root)


class Jet(tuple):
    """Nonnegative bounds on degrees 0, 1 and 2 in a complex direction."""

    def __new__(cls,a=0,b=0,c=0):
        assert min(a,b,c) >= 0
        return tuple.__new__(cls,(F(a),F(b),F(c)))

    def __add__(self,other):
        a,b,c = self
        x,y,z = other
        return Jet(a+x,b+y,c+z)

    def __mul__(self,other):
        a,b,c = self
        if isinstance(other,Jet):
            x,y,z = other
            return Jet(a*x,a*y+b*x,a*z+b*y+c*x)
        return Jet(a*other,b*other,c*other)

    __rmul__ = __mul__


def pn_caps(masses, lam, star, pair, speed, pad):
    """Complex one-direction Taylor bounds and bilinear polarization."""
    sm = sum(masses)
    w = Jet((1+sm)*(max(speed)+pad),1+sm)
    U = Jet()
    terms = []
    for floor,step,weight in [(min(star),F(1),F(1)),(min(map(min,pair)),sqrt_hi(2),sm)]:
        I,n = separation(floor,step*pad)
        r = step*I
        inv = I*Jet(1,n*r,(1+3*n*n)*r*r/2)
        direction = Jet(n,(1+n*n)*r,3*n*(1+n*n)*r*r/2)
        terms.append((inv,direction,weight))
        U += weight*inv
    acceleration = Jet()
    velocity = w*w*w*F(1,2)
    for inv,n,weight in terms:
        d = n*w
        b = 26*w*w+2*d*d
        vec = 2*(w+n*d)*d
        velocity += weight*inv*(26*w+2*n*d)*F(1,4)
        acceleration += weight*inv*inv*(n*(b*F(1,4)+2*U)+vec*F(1,2))
    return [ceil(lam*(1+sm)*factor*sqrt_hi(7*(v*v+a*a)))
            for v,a,factor in zip(velocity,acceleration,(1,1,2),strict=True)]


def newton_caps(m,star,pair,pad):
    """Newtonian acceleration and Jacobian at a real center, complex tube Hessian."""
    recoil = sum(m[j]/star[j]**2 for j in range(7))
    acc = [1/star[i]**2 + recoil + sum(m[j]/pair[i][j]**2 for j in range(7) if i != j)
           for i in range(7)]

    def difference(distance,offset):
        inv,n = separation(distance,offset)
        # At real centers the radial and transverse parts of the complex
        # trilinear map use complementary sets of input products.
        third_center = sqrt_hi(max(24**2+3*12**2,3*12**2+9**2))/distance**5
        fourth = (225*n+1050*n**3+945*n**5)*inv**6
        third = third_center + offset*fourth
        return ceil(third*offset)

    def acceleration_norm(cap,other_input):
        rows = []
        for i in range(7):
            row = [m[j]*cap(star[j],pad) for j in range(7)]
            row[i] += cap(star[i],pad)
            for j in range(7):
                if i != j:
                    t = m[j]*other_input*cap(pair[i][j],sqrt_hi(2)*pad)
                    row[i] += t
                    row[j] += t
            rows.append(row)
        return sqrt_hi(max(map(sum,rows))*max(map(sum,zip(*rows))))
    jac = acceleration_norm(lambda d,step: 2/d**3, F(1))
    hessian = acceleration_norm(lambda d,step: 6/d**4+difference(d,step), sqrt_hi(2))
    # Bound the difference operator directly. Subtracting two norm caps
    # would not control the change in the actual Hessian.
    change = acceleration_norm(difference,sqrt_hi(2))
    return norm(acc),jac,hessian,change


def bootstrap(m,rows,radius,star,outer,pair,speed,pn,field_size):
    """Check strict initial-to-half-panel inclusions before the first possible exit."""
    h = F("1.05")
    worst = [F(0)]*7
    margins = [F(1)]*7
    for i in range(7):
        eps = sum(m[j]/pair[i][j]**2 for j in range(7) if i!=j)
        eps += sum(m[j]/star[j]**2 for j in range(7)) + pn[0] + pn[1]*field_size
        C = 1/star[i]**3
        assert C*h*h < 2
        drift = outer[i]*eps*h
        for k in range(72):
            j = 28*k+2*i
            q = knot_vector(rows,j,radius)
            v = knot_vector(rows,j+14,radius)
            qdot = (v[0],v[1],v[2]+pn[0])
            r2 = product_bound(dot,q,q)
            r,R = sqrt_lo(r2[0]),sqrt_hi(r2[1])
            angular = product_bound(cross,q,qdot)
            radial = max(map(abs,product_bound(dot,q,qdot)))/r
            lo,hi = angular
            assert lo > 0 and product_bound(dot,v,v)[1] < speed[i]**2
            mismatch = max(abs(lo**2-R),abs(hi**2-r))
            D = C*(mismatch + drift*(2*hi+drift)) + eps
            change = ceil((h*radial+h*h*D/2)/(1-h*h*C/2))
            radial_speed = radial + h*(C*change+D)
            proxy = sqrt_hi(radial_speed**2 + ((hi+drift)/star[i])**2) + pn[0]
            margin = min(r-change-star[i],outer[i]-R-change,speed[i]-proxy)
            assert margin > 0, (k,i,float(r-change),float(R+change),float(proxy))
            margins[i] = min(margins[i],margin)
            worst[i] = max(worst[i],change)
    return margins,worst


def certify():
    masses,lam,rows,radius = family_inputs()
    star = list(map(F,".985 1.35 1.90 2.48 3.25 4.0 5.30".split()))
    outer = list(map(F,"1.015 1.39 1.96 2.60 3.43 4.15 5.45".split()))
    speed = list(map(F,"1.05 .89 .76 .66 .58 .53 .46".split()))
    pair = [[max(star[j]-outer[i],star[i]-outer[j]) if i!=j else F(1) for j in range(7)]
            for i in range(7)]
    assert min(map(min,pair)) > F(".33") and lam > 0
    pad = F("1e-5")
    pn = pn_caps(masses,lam,star,pair,speed,pad)
    acc,A,B,change = newton_caps(masses,star,pair,pad)
    speed2 = sum(v*v for v in speed)
    real_size = sqrt_hi(speed2+acc*acc)+pn[0]
    margins,changes = bootstrap(masses,rows,radius,star,outer,pair,speed,pn,real_size)
    second = B+pn[2]
    first = ceil(max(1,A)+pad*B+pn[1])
    log = ceil((1+A)/2+pad*B+pn[1])
    size = ceil(real_size+first*pad)
    state = sqrt_hi(sum(v*v for v in outer)+speed2)+pad
    levels2 = ceil(max(masses)*sqrt_hi(first**2+1))
    tau = F("1e-6")
    assert tau*(1+size)<pad and first*tau<1
    E = ceil(1/(1-first*tau))
    blocks = [[tau*second*E**3,first*E,E],[first*E,first*size,size],[E,size,state]]
    blocks = [[ceil(v/(1-tau)) for v in row] for row in blocks]
    event2 = max(map(sum,blocks))
    return dict(pad=pad, size=size, state=state, first=first, log=log, second=second,
                levels2=levels2, event_domain=tau, event2=event2, event2_blocks=blocks,
                masses=masses, excess=(change+pn[2])/2,
                pn0=pn[0],pn1=pn[1],pn2=pn[2],star=star,outer=outer,speed=speed,pair=pair,
                half_panel_margin=margins,radial_changes=changes)


if __name__ == "__main__":
    for key,value in certify().items():
        if isinstance(value,F):
            print(key,float(value))
        elif isinstance(value[0],F):
            print(key,list(map(float,value)))
