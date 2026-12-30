"""Signed event proofs with absolute clocks for both saved branches. No timing data in root search."""
from common import *
from bounds import NZ, TINY, CONE, HALF, ETA
from dense import source,values
from math import sin,cos,atan2,pi,floor,isqrt
from exclude import lower,ceil,read as record
import argparse

ARC=F('0.001')     # |s| for the local boxes. Full-range exclusion is separate.
AZ=F('0.001')      # observer turns
PHASE=F('0.0005')  # fraction of a return
SCALE=F('0.001')   # days per return
ONE=F(1)
ROUND=10**12
def enlarge(u,dx):
    return a(u)+ball(dx)

def mass_transfer():
    # Compare reference orbits about the nearest (moving) exact knot.
    h=THM['field']
    l=list(map(F,h['star']));p=[list(map(F,row)) for row in h['pair']]
    m=list(map(F,h['masses']))
    pad=F('.01')
    floors=[z-pad for z in l]
    pair=[[z-2*pad for z in row] for row in p]
    assert min(floors)>F('.97') and min(map(min,pair))>F('.30')
    jac=rf.newton_caps(m,floors,pair,F(0))[1]
    log=(1+jac)/2
    # Pointwise PN errors at each reference. No PN derivative on the interpolating chord.
    f=2*F(h['pn0'])+ARC*F('1e-8')*3*(1/min(floors)**2+1/min(map(min,pair))**2)
    growth=up(a(log*HALF).exp())
    def variation(j):
        return 2*EPS+sum(abs(row[j])*ARC**k for k,row in enumerate(COE[1:],1))
    e=max(rf.norm([variation(28*k+i) for i in range(28)]) for k in range(72))
    Tchange=variation(-2)
    delay=F(h['size'])*Tchange/144
    gap=up(growth*(e+HALF*f)+delay)
    assert gap<pad and variation(-1)<F('.000012')
    return dict(knot=up(e),rate=up(log),growth=growth,forcing=up(f),motion=gap,
                clock=up(Tchange),turn=up(variation(-1)))

def loc(u,n):
    # Use exact rational coordinates to select the signed leg and substep.
    j=(72*u+F(1,2))//1
    off=72*u-j
    side='left' if off>=0 else 'right'
    k=(j if off>=0 else j-1)%72
    t=abs(off)*2*n
    a0=min(t//1,n-1)
    assert 0<=a0<n and 0<=t-a0<=1
    return j//72,side,k,a0,t-a0

def localq(d,u,sign,i):
    r,side,k,j,t=loc(u*sign,d['count'])
    rec=d[side][k][j]
    x,y=values((rec[0],rec[1][2*i:2*i+2]),a(t))
    c=r*closure(A(0))
    return x*c.cos()-y*c.sin(),sign*(x*c.sin()+y*c.cos()),r

def angular(d,u,sign,i,az):
    x,y,cycle=localq(d,u,sign,i)
    t=2*A.pi()*a(az)
    dot=x*t.cos()+y*t.sin()
    cross=y*t.cos()-x*t.sin()
    assert dot>0
    return (cross/dot).atan(),cycle,(x*x+y*y).sqrt()

def proposal(d,sign,i,az,n):
    # Floating values merely locate endpoints. Sign and label checks are interval tests.
    g=gains(A(0))[i]
    q=COE[0][2*i:2*i+2]
    theta=sign*atan2(float(q[1]),float(q[0]))/(2*pi)
    u=(n+float(az)-theta)/float(g.mid())
    for _ in range(7):
        z=F(round(u*ROUND),ROUND)
        w,_,_=angular(d,z,sign,i,az)
        u-=float(w.mid())/(2*pi*float(g.mid()))
    return F(round(u*ROUND),ROUND)

def root(d,global_data,budget,sign,i,az,n,large,nz=NZ):
    kin=global_data['kin'][i]
    ev=global_data['event'][i]
    freq=F(kin['omega'])
    central=proposal(d,sign,i,az,n)
    angle,_,rad=angular(d,central,sign,i,az)
    assert abs(angle)<a('1e-7')
    slide=budget['motion'] if large else F(0)
    shift=budget['turn'] if large else F(0)
    drift=AZ if large else F(0)
    half=F(ev['angular_window'])
    add=up((a(slide)/a(kin['lo'])).asin()) if large else F(0)
    lim=up(2*A.pi()*a(drift))+(int(abs(central))+2)*shift+add
    span=ceil((lim+half+F('1e-7'))/(150*freq),ROUND)
    # Check the event number by the analytically unwrapped longitude at this s.
    m=ball(ARC) if large else A(0)
    q=horner(2*i,m);v=horner(2*i+1,m)
    ini=sign*A.atan2(v,q)/(2*A.pi())
    phi=enlarge(az,drift)
    label=ini+gains(m)[i]*enlarge(central,span)-n-phi
    # Continuous global residual, in turns. The sign of the residual may reverse.
    remainder=max(abs(F(b[i]['residual'][k])) for b in global_data['cells'] for k in [0,1])
    assert abs(label)+a(remainder)<a('.25')
    assert abs(central)+span<120
    margins=[]
    for s in (-1,1):
        delta,j,z=angular(d,central+s*span,sign,i,az)
        bound=up(2*A.pi()*a(drift))+abs(j)*shift+add
        assert abs(delta)+a(bound)<a(CONE)
        slack=down(s*delta)-bound-half
        if slack<=0:raise ValueError(('signed transit bracket',i,n,slack))
        margins.append(slack)
    # An interval bound on the angular offset throughout the bracket follows
    # from monotonicity and the common label at the two endpoints.
    # At the true event compare delay to the nominal distance at central.
    rerr=F(kin['radial'])*151*span+slide+TINY+F(global_data['star']['position'])
    # Inclination and bounded nominal event offset at the actual local mass.
    rerr+=F(kin['hi'])*(nz**2+half**2/2)
    delay=a(LAM).sqrt()*(rad+ball(rerr))/horner(-2,m)
    assert delay>0
    bjd=enlarge(central,span)-delay
    return bjd,dict(mid=central,span=span,min_sign_margin=min(margins),
        distance=pair(rad+ball(rerr)),return_at_center=central//1,
        panel_at_center=(central*72//1)%72)

def compute(d,records,large=False,geometry=None,nz=NZ):
    ctx.prec=144
    b=mass_transfer()
    data=record('results/global.json')
    if geometry is not None:data=dict(data,event=geometry)
    geometries=read_input('geometry.json')
    sets={}
    for k,sign in [('forward',1),('reverse',-1)]:
        S,phase,az=map(F,geometries[k]['params'])
        shifts=geometries[k]['shifts']
        scale=enlarge(S,SCALE if large else 0)
        ph=enlarge(phase,PHASE if large else 0)
        rows=[]
        event={}
        residual={}
        for tag,t in records.items():
            errors=[]
            for p,n,stamp,*_ in t:
                i=P.index(p)
                key=p+str(n)
                assert key not in event
                a0,r=root(d,data,b,sign,i,az,n+shifts[i],large,nz)
                event[key]=a0
                y=8000+scale*(a0-ph)
                r.update(planet=p,epoch=n,group=tag,bjd_minus_2450000=pair(y,10**12))
                if stamp is not None:
                    e=(y-a(stamp))*86400
                    r['residual_seconds']=pair(e,10**6)
                    errors.append(e)
                rows.append(r)
            if errors:
                lo=sum(e.abs_lower()**2 for e in errors)/len(errors)
                hi=sum(e.abs_upper()**2 for e in errors)/len(errors)
                residual[tag]=[str(down(lo.sqrt(),10**6)),str(up(hi.sqrt(),10**6))]
        gap=scale*(event['h140']-event['b1964'])*86400
        print(k,'expanded' if large else 'central','lag s',pair(gap,10**6),
              'lag bounds',float(gap.lower()),float(gap.upper()),
              'Spitzer RMS minutes',*[float(F(v)/60) for v in residual['spitzer']],flush=True)
        assert (gap<-30000 if sign==1 else gap>20000)
        sets[k]=dict(rows=rows,rms_seconds=residual,signed_h_minus_b_seconds=pair(gap,10**6))
    return dict(set=sets,transfer=b,large=large)

def catalog():
    tr=read_input('spitzer.json')
    j=read_input('legacy-jwst.json')
    rows=dict(spitzer=tr['observations'],jwst23=j['agol'],jwst11=j['other'])
    blind=read_input('index.json')
    for name in ('prime','incidental','ground'):
        rows[name]=[[p,n,None] for p,n,_ in blind[name]]
    return rows
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--record',action='store_true')
    args=ap.parse_args()
    tape=source()
    out={name:compute(tape,catalog(),v) for name,v in [('central',False),('expanded',True)]}
    save_or_check(BASE/'results/roots.json',out,args.record)

