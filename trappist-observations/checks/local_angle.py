"""Bracket a single visible event near a proposed date in the repeating set.

The proposition can be chosen by any means. Verify it on the entire spatial
entrance ball via the continuous reference and local comparison force.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
from exclude import read,lower,ceil
from bounds import apparent,star_motion

def point(i,u,s,kin):
    """Forward center unwrapped angle at u returns from entrance."""
    j=round(u*72)
    k=j%72
    q=horner(2*i,s);r=horner(2*i+1,s)
    p=28*k+2*i
    x,y,v,w=[horner(h,s) for h in (p,p+1,p+14,p+15)]
    gain=gains(s)[i]
    tp=2*A.pi()
    t=tp*gain*k/72
    X=x*t.cos()+y*t.sin()
    Y=y*t.cos()-x*t.sin()
    dot=q*X+r*Y
    assert dot>0
    residual=((q*Y-r*X)/dot).atan()
    assert abs(residual)<a('.05')
    az=A.atan2(r,q)/tp
    assert az.rad()<a('.001')
    start=az+gain*j/72+residual/tp
    t=horner(-2,s)*a(u-F(j,72))
    assert abs(t)<a('1.05')
    distance=(x*x+y*y).sqrt()
    inv=2/distance-(v*v+w*w)
    assert inv>0
    omega=inv*inv.sqrt()
    ec=1-distance*inv
    es=(x*v+y*w)*inv.sqrt()
    ecc=abs(ec)+abs(es)
    assert ecc<a('.05')
    E0=t*omega
    E=E0+ball(2*ecc)
    for _ in range(10):E=E0+ec*E.sin()-es*(1-E.cos())
    f=1-(1-E.cos())/(inv*distance)
    g=t-(E-E.sin())/omega
    dot=f*(x*x+y*y)+g*(x*v+y*w)
    assert dot>0
    increment=(g*(x*w-y*v)/dot).atan()
    floor=F(kin['lo'])
    eps=F(kin['accel'])-1/floor**2
    assert eps>0 and F(kin['Khi'])*F('1.05')/floor**2<F('1.3')
    rho=floor-F('.015')
    L=a(2/rho**3)
    z=L.sqrt()
    term=z*abs(t)
    pv=a(THM['field']['pn0'])
    displacement=a(eps)*(term.cosh()-1)/L+pv*term.sinh()/z
    assert abs(displacement)<a(floor-rho)
    budget=(abs(displacement)/a(floor)).asin()
    assert budget<a('.001')
    return start+(increment+ball(budget))/tp

def prepare(nu=F('.004')):
    ctx.prec=160
    d=read('results/global.json')
    kin=[{k:F(v) for k,v in row.items()} for row in d['kin']]
    star=star_motion()
    assert nu<=F('.0085')
    event=apparent(kin,star,nu)
    return kin,star,event

def root(controls,candidate,planet,epoch,date,*,positive_clock=False):
    kin,star,event=controls
    i=P.index(planet)
    w=kin[i]
    s=a(candidate['s'])
    S=F(candidate['S'])
    az=F(candidate['phase_angle'])
    origin=F(candidate['epoch'])
    sign=candidate['sigma']
    assert S>0 and sign in (-1,1) and 0<=az<1 and abs(s)<=1
    if not positive_clock:assert 35<=S<=37
    h=epoch+int(candidate['k'+planet])
    assert h==epoch+candidate['k'+planet]
    lim=event[i]['half_turns']
    def value(u):return sign*point(i,sign*u,s,w)-a(h+az)
    # Numerical proposals at rational times, then strict interval signs.
    u=(date-origin)/S
    if positive_clock:
        # A nearly correct gap need not put either event close to the
        # observed clock. Start this diagnostic at its specified revolution.
        u=down(((a(h+az)-sign*point(i,F(0),s,w))/gains(s)[i]).mid())
    for _ in range(2):
        y=value(u)
        assert abs(y)<a('.2')
        u-=down((y/gains(s)[i]).mid())
    span=up((abs(value(u))+a(lim))*2*A.pi()/a(150*w['omega']))+F('1e-10')
    low=value(u-span);high=value(u+span)
    assert low< -a(lim) and high>a(lim)
    assert max(abs(low),abs(high))*2*A.pi()<a('.075')
    assert (abs(u)+span)*151<18500
    # A front event has positive signed delay. Use the projection of the star
    # at its own emission time to get the lower bound on the planet delay.
    near=a(LAM).sqrt()*a(event[i]['front']-star['position'])/151
    far=event[i]['delay_model']/150
    assert near>0 and near<a(far)
    left=origin+S*(u-span-far);right=origin+S*(u+span-down(near))
    assert left<right
    seconds=[lower((left-date)*86400),ceil((right-date)*86400)]
    return dict(planet=planet,epoch=epoch,unwrapped=h,center=u,half_returns=span,
        first_angle=pair(low),last_angle=pair(high),date=[lower(left,10**12),ceil(right,10**12)],
        residual_s=seconds,slack_turns=down(min(-low,high)-a(lim)))

