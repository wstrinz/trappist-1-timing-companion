"""Uniform analytic bounds for the spatial lift, 72 panels and signed event."""
from fractions import Fraction as F
from flint import ctx
from field import sqrt_hi, ceil
from complex_field import certify as field
from homological import bounds as spectrum
from metric import SCALE
from spatial import pinned, a, nominal, HERE
from transport import rounded

def up(x):
    """Round a positive rational up. Keep iterations independent of input denominator growth."""
    assert x>=0
    return ceil(x,10**16)

def supersolution(linear,nonlinear):
    """Strict upper solution of z > linear + nonlinear*z^2."""
    assert linear>0 and nonlinear>0
    if 4*linear*nonlinear>=1:
        raise ValueError("quadratic inclusion failed")
    z=linear
    for _ in range(100):
        z=up(linear+nonlinear*z*z)+F(1,10**15)
        if z>linear+nonlinear*z*z and 2*nonlinear*z<1:
            return z
    raise ValueError("could not isolate upper root")

def lift(r,embed,level,L2,rho=F("1e-6")):
    v=supersolution(embed,r*level*L2/2)
    D=up(level*L2*v*v/2)
    assert embed+r*D<v and r*v<rho
    assert level*L2*rho<1
    return v,D

def form_bounds(data,r):
    # c times the physical pullback. Its perturbation depends on DL - DL(0).
    h,J=data["embed"],data["level"]
    L2=data["field"]["levels2"]
    v,D=lift(r,h,J,L2,data["field"]["pad"])
    e=J*L2*r*v
    d=h*e/(1-e)
    multiplier=SCALE*data["mass_max"]
    return dict(form_radius=r,form_variation=up(multiplier*d*(2*h+d)),
                form_derivative=up(2*multiplier*J*L2*h**3))

def transport_inputs():
    ctx.prec=192
    fields=field()
    gap=spectrum()
    assert gap["metric_lo"]==1 and gap["metric_hi"]==F("1.0426")
    def read(name):
        return pinned(HERE/(name+"-transport.json"),TRANSPORT_PINS[name])
    p,n=read("planar"),read("normal")
    assert p["scale"]==n["scale"]==SCALE and p["block"]=="planar" and n["block"]=="normal"
    def maximum(x,y):return max(F(x),F(y))
    def both(key):return [maximum(l,r) for l,r in zip(p[key],n[key],strict=True)]
    d={k:maximum(p[k],n[k]) for k in ("embed","extract","level")}
    d["prefix"],d["suffix"]=both("prefix"),both("suffix")
    d["segments"]=[[maximum(l,r) for l,r in zip(u,v,strict=True)] for u,v in zip(p["segments"],n["segments"],strict=True)]
    d["event_suffix"]=list(map(F,p["event_suffix"]))
    d.update(event=F(p["event"]),event_linear=F(p["event_linear"]))
    h=nominal()[1].upper()/144
    log=a(fields["log"])
    d["growth"]=F(rounded((h*log).exp()))
    # Integral of exp(3 L |t-t_j|) over the nearest-knot half-cell.
    weight=F(rounded(((3*h*log).exp()-1)/(3*log)))
    d["weights"]=[weight]+[weight*2]*71+[weight]
    d.update(field=fields,spectrum=gap)
    from spatial import chart
    d["mass_max"]=max(map(F,chart["masses"]))
    assert all(len(v)==73 for v in [d["prefix"],d["suffix"],d["weights"],d["segments"],d["event_suffix"]])
    return d

def analytic(d,r):
    """Bounds relative to the G norm of the input, valid on a complex ball."""
    h=d["field"]
    v,D=lift(r,d["embed"],d["level"],h["levels2"])
    Z=[]
    force=[]
    for i,(linear,row,w) in enumerate(zip(d["prefix"],d["segments"],d["weights"],strict=True)):
        assert len(row)==i+1 and row[-1]==1
        previous=row[0]*D+sum(gain*b for gain,b in zip(row[:-1],force))
        z=supersolution(up(linear+r*previous),r*h["second"]*w/2)
        Z.append(z)
        force.append(up(h["second"]*w*z*z/2))
    tube=up(d["growth"]*max(Z))
    if r*tube>=h["pad"]:
        raise ValueError("complex trajectory leaves the field tube")
    def correction(gains):
        return up(gains[0]*D+sum(x*y for x,y in zip(gains,force,strict=True)))
    raw=correction(d["segments"][-1])
    event=correction(d["event_suffix"])
    before=up(d["prefix"][-1]+raw*r)
    k=d["event"]*h["event2"]/2
    w=supersolution(up(d["event_linear"]+r*(event+k*before**2)),r*k)
    joint=sqrt_hi(before**2+w**2)
    if max(before,w)*r>=h["event_domain"] or 2*k*joint*r>=1:
        raise ValueError("signed event domain or contraction failed")
    short=up(h["event2"]*joint*joint/2)
    endpoint=up(before+r*short)
    assert r*endpoint<F("1e-6")
    fixed=correction(d["suffix"])
    beta=up(fixed+d["extract"]*short)
    return dict(radius=r,beta=beta,lift_linear=d["embed"],lift_quadratic=D,
                lifted=v,trajectory=tube,terminal=before,event=w,event_contraction=up(2*k*joint*r),
                endpoint=endpoint,fixed_beta=fixed,event_beta=up(d["extract"]*short),
                lift_beta=up(d["suffix"][0]*D),largest_prefix=max(d["prefix"]),
                largest_suffix=max(d["suffix"]),largest_segment=max(map(max,d["segments"])))

TRANSPORT_PINS={
    "planar":"72120d26fdc42dfdb7f7c809037340961d0e9cd77f4ff3cdf0cafd2687aa84db",
    "normal":"dc0788d3dfdc96a4443b069188b4db90c6c69cc9c575d20c4d5ca62c7ee7cf09",
}
if __name__=="__main__":
    data=transport_inputs()
    print("Conversions",float(data["embed"]),float(data["extract"]))
    print("lift form", {k:float(v) for k,v in form_bounds(data,F("1e-6")).items()})
    for exp in range(15,5,-1):
        try:result=analytic(data,F(1,10**exp))
        except ValueError as exc:
            print("first failed radius",exp,exc)
            break
        if exp==15:print({k:float(v) for k,v in result.items()})
        print(exp,float(result["beta"]),float(result["beta"]*result["radius"]))
