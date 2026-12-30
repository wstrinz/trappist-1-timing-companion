"""Whole-interval kinematics, two-sided spatial confinement, and retarded transit geometry.
All decimal bounds in the certificate are exact rational numbers. See PROOF.md.
"""
from common import *
import argparse

N=128
SLOW,SHIGH=F(35),F(37)
NZ=F('0.004')
HALF=F('1.05')
CONE=F('0.075')
ROBS=F('.048')
TINY=F('1e-6')
ETA=F('.000278')
GEO=THM['geometry']
LABEL='1000000'

def flights():
    p=THM['results'][LABEL]
    r=F(p['outer'])
    assert p['degree']==11 and F(p['free_start'])==F('1.03e-12')
    H=r*r*(1-F(p['distortion']))
    drift=F(p['drift'])
    score=F(p['energy_ratio'])+N*drift/H
    disk=next(d for d in THM['rotation']['rows'] if F(d['radius'])>=r)
    delta=F(disk['beta'])*r
    small=F('.92')
    assert H>0 and 0<score<small**2 and delta+small<1
    assert F(p['outgoing'])<F(THM['energy']['radius'])
    # Absolute comparison in the observer's inertial frame, including the
    # signed preimages. At most N clock and N rotation corrections enter.
    w=F(p['event'])
    assert F(disk['event'])*r<=w<F("3.710e-10")
    reach=F(p['orbit'])+N*w*(F(THM['field']['size'])+F(THM['field']['state']))
    assert 0<reach<TINY<F(THM['field']['pad'])
    assert N*(150-w)>19000
    return dict(returns_each_direction=N,free=F(p['free_start']),barrier=r,energy_ceiling=up(score),
        preimage_fraction=small,nonlinear_fraction=up(delta),event_joint=w,cartesian=up(reach))

def kinematics():
    h=rf.certify()
    assert json.loads(json.dumps(h,default=str))==THM['field']
    assert h['first']<F('2.1') and h['size']<F('2.3') and h['second']<7
    m,L,U,pair=h['masses'],h['star'],h['outer'],h['pair']
    assert h['pn0']<F('3e-6') and h['pn1']<F('1.7e-5')
    ans=[]
    for i in range(7):
        eps=sum(m[j]/pair[i][j]**2 for j in range(7) if j!=i)
        eps+=sum(m[j]/L[j]**2 for j in range(7))+h['pn0']+h['pn1']*h['size']
        # Symmetric radial equation with constant positive restoring term.
        C=1/L[i]**3
        drift=U[i]*eps*HALF
        kmin,kmax,rmax=F(10),F(0),F(0)
        for k in range(72):
            j=28*k+2*i
            q=rf.knot_vector(COE,j,EPS)
            v=rf.knot_vector(COE,j+14,EPS)
            qdot=(v[0],v[1],v[2]+h['pn0'])
            r2=rf.product_bound(rf.dot,q,q)
            r,R=rf.sqrt_lo(r2[0]),rf.sqrt_hi(r2[1])
            lo,hi=rf.product_bound(rf.cross,q,qdot)
            assert lo>drift
            kmin,kmax=min(kmin,lo-drift),max(kmax,hi+drift)
            initial=max(map(abs,rf.product_bound(rf.dot,q,qdot)))/r
            D=C*(max(abs(lo**2-R),abs(hi**2-r))+drift*(2*hi+drift))+eps
            change=h['radial_changes'][i]
            D+=(C-1/U[i]**3)*change
            rmax=max(rmax,initial+HALF*D)
        acc=eps/L[i]+2*kmax*rmax/L[i]**3
        raw=1/L[i]**2+eps
        assert 0<kmin/U[i]**2<=kmax/L[i]**2 and 2*HALF*kmax/L[i]**2<F('2.4')
        ans.append(dict(lo=L[i],hi=U[i],V=h['speed'][i]+h['pn0'],Klo=down(kmin),Khi=up(kmax),
          radial=up(rmax),accel=up(raw),angular_accel=up(acc),omega=down(kmin/U[i]**2),
          interp=up(a(acc*HALF**2)/(4*A.pi()))))
    return ans

def star_motion():
    # Coordinate motion of the ADM star, including its direct velocity correction.
    # q and v below are raw relative positions and proxies.
    mu=sum(map(F,THM['field']['masses']))
    assert mu<F('.00025') and 0<LAM<ETA*ETA
    W0=mu*F("1.051")
    W=F('1.052')
    A0=mu*F('2.3')
    B=F('2.31')
    assert W0+F('1.051')<W and A0+F('2.3')<B
    l=F('.984')
    assert min(map(F,THM['field']['star']))-TINY>l
    correction=LAM*(W0**3/2+mu*(12*W0+16*W)/(4*l))
    v=up(W0+correction)
    J=F('1.052')/l
    # |d(n (n.w))/dt| <= 2 J W+B for the radial unit n.
    acc=up(A0+LAM*(3*W0**2*A0/2+mu*(J*(12*W0+16*W)+12*A0+16*B+4*J*W)/(4*l)))
    pos=up(mu*F('5.46')+N*152*(correction+mu*F('3e-6')))
    assert v<F('.0003') and acc<F('.0006') and pos<F('.002')
    return dict(speed=v,accel=acc,position=pos,velocity_increment=up(correction))

def apparent(kin,star,nz=NZ,err=TINY,require_inside=True):
    # The separate b-only test also considers inclinations too large for h.
    nu_limit=F('.061') if len(kin)==1 and not require_inside else F('.0114')
    assert 0<=nz<=nu_limit and 0<=err<=TINY
    v0,b0,r0=(star[k] for k in ['speed','accel','position'])
    result=[]
    for k in kin:
        l,u,vt,h,r,a0=[k[t] for t in ('lo','hi','V','Klo','radial','accel')]
        # D=R_p(t)-R_0(s) with both emitting at the same retarded time.
        speed=vt+F('2.1')*err
        acc=a0+F(22)*err
        V=speed+v0
        B=acc+b0
        tau=up(ETA*(u+err)/(1-ETA*v0))
        sp=up(ETA*(V+v0)/(1-ETA*v0))
        spp=up(ETA*(B+b0*(1+sp)**2)/(1-ETA*v0))
        assert tau<F('.0016') and sp<F('.00031')
        pos=err+tau*v0
        vel=F('2.1')*err+b0*tau+sp*v0
        dd=B+b0*(1+sp)**2+v0*spp
        # Sky coordinates (X,Y), perpendicular to projected sightline and
        # parallel to the tilted vertical, on |angular offset| <= CONE.
        dx=down(h/u*(1-CONE*CONE/2)-r*CONE-vel)
        dy=up(nz*(r+vt*CONE)+vel)
        ymax=nz*u+pos
        dmax=u*CONE+pos+ymax
        front=down((1-nz*nz)*(1-CONE**2/2)*l-pos)
        low=down(dx*dx-dmax*dd)
        high=up((vt+vel)**2+dmax*dd)
        assert dx>0 and low>0 and front>F('.97')
        # g=XX'+YY'. Strict opposite signs outside +/-alpha (radians).
        # sin a >= a*(1-CONE^2/6) on [0,CONE].
        rootx=up(ymax*dy/dx)
        alpha=up((pos+rootx)/(l*(1-CONE**2/6)))+F('1e-12')
        assert alpha<CONE and (l*alpha*(1-CONE**2/6)-pos)*dx>ymax*dy
        impact=up(rootx+ymax)
        if require_inside:assert impact<ROBS
        assert l*CONE*(1-CONE**2/6)-pos>F('.06')
        assert l*(1-nz*nz)*(1-CONE*CONE/2)>pos
        # At any root, D.n differs from nominal star-relative radius
        # by at most these inclination, displacement and aberration terms.
        margin=pos+u*(nz*nz+alpha*alpha/2)
        ldate=down(1-ETA*V); hdate=up(1+ETA*V)
        assert ldate>0
        kappa=up(a(LAM).sqrt()*a(r0+u+err))
        result.append(dict(angular_window=alpha,half_turns=up(a(alpha)/(2*A.pi())),
          sky_error=up(pos),velocity_error=up(vel),perp_speed=dx,vertical_speed=dy,
          impact=impact,front=front,slope_t=[low,high],delay_model=kappa,
          slope_arrival=[down(low/hdate**2),up(high/ldate**2)],retard_lower=ldate,
          retard_upper=hdate,star_leg=tau,los_error=up(margin)))
    return result

def longitudes(kin,bins=64):
    # Every mass and every real time. Remove winding kW/72 and the
    # corresponding fractional closing angle BEFORE bounding the residual.
    co=[[a(x) for x in row] for row in COE]
    def at(i,z):
        w=co[-1][i]
        for row in co[-2::-1]:w=row[i]+w*z
        return w+ball(EPS)
    result=[]
    for j in range(bins):
        s=a(F(2*j-bins,bins)).union(a(F(2*j+2-bins,bins)))
        gain=gains(s)
        cells=[]
        for i in range(7):
            q0=at(2*i,s);p0=at(2*i+1,s)
            theta=A.atan2(p0,q0)/(2*A.pi())
            assert theta.rad()<a('.01')
            envelope=A(0)
            for m in range(1,72):
                x,y=at(28*m+2*i,s),at(28*m+2*i+1,s)
                t=2*A.pi()*gain[i]*m/72
                c,d=t.cos(),t.sin()
                xx=x*c+y*d
                yy=y*c-x*d
                dot=q0*xx+p0*yy
                cross=q0*yy-p0*xx
                assert dot>0
                v=(cross/dot).atan()
                assert abs(v)<a('.05')
                envelope=envelope.union(v/(2*A.pi()))
            error=kin[i]['interp']
            lo,hi=down(envelope)-error,up(envelope)+error
            cells.append(dict(gain=list(map(F,pair(gain[i]))),az=list(map(F,pair(theta))),residual=[lo,hi]))
        result.append(cells)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--record',action='store_true')
    p.add_argument('--bins',type=int,default=64)
    args=p.parse_args()
    print('Two-sided event bound',flights())
    ctx.prec=144
    kin=kinematics()
    star=star_motion()
    event=apparent(kin,star)
    print('star',star)
    for i,d in enumerate(event):
        print(P[i],{k:float(d[k]) for k in ('impact','front','angular_window','delay_model')},
              'slope',list(map(float,d['slope_arrival'])))
    l=longitudes(kin,args.bins)
    print('longitude spreads',[float(max(cell[i]['residual'][1]-cell[i]['residual'][0] for cell in l)) for i in range(7)])
    out=dict(flights=flights(),kin=kin,star=star,event=event,cells=l)
    save_or_check(BASE/'results/global.json',out,args.record)

