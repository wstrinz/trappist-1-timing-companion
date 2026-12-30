"""Effective reduced power bounds from the physical bordered and shifted inverse margins."""
from verify_record import root,load,bounds,digest,F
from math import isqrt
import json

def sqrt_upper(x):
    assert x>=0
    denominator=10**16
    k=isqrt((x.numerator*denominator**2)//x.denominator)
    q=F(k,denominator)
    return q if q*q==x else F(k+1,denominator)

def geometry(chart,poly,anchor):
    masses=list(map(F,chart["masses"]));lower=masses.copy();upper=masses.copy()
    width=F(poly["parameter_size"]);lower[2]-=width;upper[2]+=width
    assert len(masses)==7 and min(lower)>0
    gmax=max(upper);gmin=min(lower)/(1+sum(upper))
    scale=sqrt_upper(gmax/gmin)
    # G=diag(m)-m m^T/(1+sum(m)). Weighted Cauchy-Schwarz gives
    # gmin I <= G <= gmax I. L=diag(sqrt(G),sqrt(G)) normalizes Omega.
    radius=F(anchor["shooting_radius"]);coefs=poly["coefficients"]
    amax=[sum(abs(F(row[j])) for row in coefs)+radius for j in range(28)]
    for j,v in poly["exact_phase"].items():amax[int(j)]=abs(F(v))
    low,high=map(F,anchor["axial_momentum_interval"]);momentum=max(low,-high)
    assert momentum>0
    # The tilt columns pair to Jz. Their squared Frobenius norm after
    # normalization is at most gmax times the sum of squared coordinates.
    normal_form_inverse=1+gmax*sum(x*x for x in amax)/momentum
    return scale,normal_form_inverse

def shift_error_budget(segment,shifted,errors):
    assert len(errors)==72 and min(errors)>=0
    inside=bounds(segment["largest_segment"])[1]
    pref=max(F(1),bounds(segment["prefix"])[1])
    peak=max(errors)
    direct=inside*sum(errors[:-1])
    terminal=bounds(segment["terminal_forcing"])[1]*peak
    gains=shifted.get("terminal_gains")
    if gains is not None:
        assert len(gains)==72 and min(gains)>=0 and gains[-1]>=1
        terminal=min(terminal,sum(v*e for v,e in zip(gains,errors)))
    theta={}
    for rec in shifted["shifts"]:
        sign=rec["shift"]
        theta[sign]=min(bounds(rec["inverse_norm"])[1]*peak,
                        direct+pref*shifted["return_inverse_upper"][sign]*terminal)
    return direct,terminal,theta

def slab_power(mode,scale,normal_form_inverse,segment,shifted,errors,bordered_norm,q):
    dim=28 if mode=="planar" else 14
    assert mode in ("planar","normal") and 0<=q<1
    direct,terminal,theta=shift_error_budget(segment,shifted,errors)
    assert direct<1 and max(theta.values())<1
    inside=bounds(segment["largest_segment"])[1]
    pref=max(F(1),bounds(segment["prefix"])[1])
    full=inside+terminal*pref/(1-direct)
    conv=scale*sqrt_upper(F(dim))
    Q=conv*full
    caps={}
    for rec in shifted["shifts"]:
        sign=rec["shift"]
        B=bounds(rec["inverse_norm"])[1]
        R=shifted["return_inverse_upper"][sign]
        # A unit forcing at seam 71 produces model entrance norm <= R.
        # Only homogeneous prefixes propagate this input to the other knots.
        knots=min(B,pref*R)/(1-theta[sign])
        # The physical entrance solves the model return equation with the
        # original terminal forcing plus the propagated panel errors.
        entrance=min(knots,R*(1+terminal*knots))
        caps[sign]=conv*entrance
    if mode=="planar":
        # A tangent RHS in the retained closing rows solves the reduced
        # plus-one equation using the bordered inverse. The two remaining
        # residual components vanish by the physical invariant minor.
        assert set(caps)=={1};caps[-1]=conv*bordered_norm/(1-q)
        form_inverse=F(1)
    else:
        assert set(caps)=={-1,1};form_inverse=normal_form_inverse
    # H = Omega*(Q-Q^-1); (Q-Q^-1)^-1 is half the sum of the two
    # shifted inverses. Nominal positivity and nonsingularity give H>0.
    power=sqrt_upper(Q*(caps[-1]+caps[1])*form_inverse)
    return dict(dimension=dim-(4 if mode=="planar" else 2),normalized_power_upper=str(power),
                euclidean_power_upper=str(scale*power),return_norm_upper=str(Q),
                plus_identity_inverse_upper=str(caps[1]),minus_identity_inverse_upper=str(caps[-1]))

def record_geometry():
    chart=root.parent/"trappist-mass-continuation"/"inputs/chart35-proposal.json"
    poly=root/"family-polynomial.json";anchor=root/"family-anchor.json"
    assert digest(chart)==load(root/"inputs/score36.json")["chart"] and load(anchor)["polynomial"]==digest(poly)
    scale,normal=geometry(load(chart),load(poly),load(anchor))
    out=dict(chart=digest(chart),polynomial=digest(poly),anchor=digest(anchor),
             normalized_interval=["-1","1"],shooting_radius=load(anchor)["shooting_radius"],
             coordinate_condition_upper=str(scale),normal_reduced_form_inverse_upper=str(normal),
             planar_reduced_form_inverse_upper="1",
             scope="Uniform reduced-coordinate geometry on the shooting tube.")
    (root/"family-power-geometry.json").write_text(json.dumps(out,indent=2))
    print("coordinate condition",float(scale),"normal form inverse",float(normal))

if __name__=="__main__":record_geometry()
