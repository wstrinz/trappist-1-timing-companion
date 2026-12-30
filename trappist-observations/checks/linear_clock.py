"""Enclose the true 157 arrival times by affine functions with shared arguments.
No interpolation of pointwise integration errors or exact-family derivatives.
"""
from local_angle import *
import angles
from exclude import sqrt_lower
from functools import lru_cache
from itertools import combinations
from math import isqrt
DAY=86400
CUTS=(angles.RMS_CUT,angles.MAX_CUT)
Q=10**16
def middle(z):return down(a(z).mid(),Q)
def coord(z):return z.z if isinstance(z,Jet) else a(z)
def deriv(z):return z.d if isinstance(z,Jet) else A(0)
class Jet:
    def __init__(self,val,slope=0):
        self.z=a(val);self.d=a(slope)
    def __add__(self,v):return Jet(self.z+coord(v),self.d+deriv(v))
    __radd__=__add__
    def __neg__(self):return Jet(-self.z,-self.d)
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):return Jet(self.z*coord(v),self.z*deriv(v)+self.d*coord(v))
    __rmul__=__mul__
    def recip(self):
        assert self.z>0
        return Jet(1/self.z,-self.d/(self.z*self.z))
    def __truediv__(self,v):return self*(v if isinstance(v,Jet) else Jet(v)).recip()
    def __rtruediv__(self,v):return self.recip()*v
    def sqrt(self):
        assert self.z>0
        m=self.z.sqrt()
        return Jet(m,self.d/(2*m))
    def sin(self):return Jet(self.z.sin(),self.z.cos()*self.d)
    def cos(self):return Jet(self.z.cos(),-self.z.sin()*self.d)
def geometry():
    ctx.prec=160
    d,obs,weights=angles.data()
    kin,star,inside=prepare(F('.0085'))
    event=apparent(kin,star,F('.0114'),require_inside=False)
    assert kin[-1]['lo']*F('.0114')-event[-1]['sky_error']>F('.06')
    assert star=={k:F(v) for k,v in d['star'].items()}
    assert json.loads(json.dumps(event,default=str))==json.loads((BASE/'results/wide.json').read_bytes())['event']
    assert len(d['cells'])==64 and len(obs)==157
    return dict(d,event=event,kin=kin,star=star),[(i,n,t*DAY) for i,n,t in obs],weights
def intercept(b,weights,K):
    val,radius,period,drift,_=b
    z=[k+w[0]-c for k,w,c in zip(K,weights,val,strict=True)]
    r=[ab*h+max(CUTS[1]*ab,CUTS[0]*m)/p for (mu,ab,m),h,p in zip(weights,radius,period,strict=True)]
    pairs=[]
    for i,j in combinations(range(7),2):
        m=W[i]-W[j]
        pairs.append(((z[i]-z[j]-r[i]-r[j])/m,(z[i]-z[j]+r[i]+r[j])/m))
    L=max(t[0] for t in pairs);H=min(t[1] for t in pairs)
    assert 0<L<=H
    v=min((W[i]+drift[1])*H-z[i]+r[i] for i in range(7))
    u=max((W[i]+drift[0])*L-z[i]-r[i] for i in range(7))
    assert u<v
    return (lower(u,Q),ceil(v,Q))
def period_range(b,obs):
    seq=[(n,t) for i,n,t in obs if i==0]
    j,x=min(seq);k,y=max(seq)
    assert k-j==880
    # Pairwise allowances under either cutoff.
    e=max(2*CUTS[1],isqrt(2*len(obs)*CUTS[0]**2)+1)
    g,h=[W[0]+v for v in b[3]]
    s=b[1][0]*2
    assert s<1 and y-x>e
    lo=max(35*DAY,lower((y-x-e)*g/(k-j+s),10**6))
    hi=min(37*DAY,ceil((y-x+e)*h/(k-j-s),10**6))
    assert lo<hi
    return lo,hi
def problem(q,geo):
    d,obs,weights=geo
    assert type(q)==int and 0<=q<64
    positive=angles.box(d,q,1,weights)
    b=angles.box(d,q,-1,weights)
    assert not positive[-1] and len(b[-1])==1
    K=b[-1][0]
    return dict(cell=q,sign=-1,K=K,s=(F(q-32,32),F(q-31,32)),psi=intercept(b,weights,K),
                  clock=period_range(b,obs))
def halfway(v):return (v[0]+v[1])/2
def halfwidth(v):return (v[1]-v[0])/2

class Kernel:
    def __init__(self,range_s,geo):
        self.geo=geo
        self.z=interval(range_s)
        self.mid=a(halfway(range_s))
        self.tp=A.pi()*2
        self.range_s=range_s
        self.pack={}
        self.T=self.term(-2)
        self.g=self.term(-1)
        assert self.T.z>150 and self.T.z<151
        self.gcenter=gains(self.mid)
    def term(self,index):
        if index not in self.pack:
            x=a(COE[-1][index]);dx=A(0)
            for row in COE[-2::-1]:
                dx=dx*self.z+x
                x=x*self.z+a(row[index])
            self.pack[index]=Jet(x+ball(EPS),dx)
        return self.pack[index]
    def guess(self,i,u):
        tp=self.tp
        j=round(u*72);k=j%72;p=28*k+2*i
        def at(a0):
            key=(a0,)
            if key not in self.pack:self.pack[key]=horner(a0,self.mid)
            return self.pack[key]
        q,r=at(2*i),at(2*i+1)
        x,y,v,w=[at(b) for b in (p,p+1,p+14,p+15)]
        alpha=tp*self.gcenter[i]*k/72
        X=x*alpha.cos()+y*alpha.sin()
        Y=y*alpha.cos()-x*alpha.sin()
        dot=q*X+r*Y
        assert dot>0
        az=A.atan2(r,q)/tp
        assert az.rad()<a('.001')
        offset=((q*Y-r*X)/dot).atan()/tp
        assert abs(offset)<a('.008')
        angle=az+self.gcenter[i]*j/72+offset
        t=at(-2)*a(u-F(j,72))
        R=(x*x+y*y).sqrt()
        B=2/R-(v*v+w*w)
        assert B>0
        freq=B*B.sqrt()
        ec=1-R*B
        es=(x*v+y*w)*B.sqrt()
        amp=abs(ec)+abs(es)
        assert amp<a('.05')
        U=t*freq
        E=U+ball(2*amp)
        for _ in range(12):E=U+ec*E.sin()-es*(1-E.cos())
        f=1-(1-E.cos())/(B*R)
        g=t-(E-E.sin())/freq
        dot=f*(x*x+y*y)+g*(x*v+y*w)
        assert dot>0
        phi=(g*(x*w-y*v)/dot).atan()
        return angle+phi/tp
    def local(self,i,u):
        tp=self.tp;dn=self.geo[0];h=dn['kin'][i]
        j=round(u*72);ell,k=divmod(j,72)
        p=28*k+2*i
        q,r=self.term(2*i).z,self.term(2*i+1).z
        x,y,v,w=[self.term(b) for b in (p,p+1,p+14,p+15)]
        # Check the same lifted branches on the parameter box.
        alpha=(tp*W[i]+base_angle()+self.g.z)*k/72
        X=x.z*alpha.cos()+y.z*alpha.sin()
        Y=y.z*alpha.cos()-x.z*alpha.sin()
        az=A.atan2(r,q)/tp
        assert az.rad()<a('.001') and q*X+r*Y>0
        assert abs(((q*Y-r*X)/(q*X+r*Y)).atan())<a('.05')
        t=self.T*a(u-F(j,72))
        assert abs(t.z)<a('1.05')
        R=(x*x+y*y).sqrt()
        B=2/R-(v*v+w*w)
        freq=B*B.sqrt()
        ec=1-R*B
        es=(x*v+y*w)*B.sqrt()
        amp=abs(ec.z)+abs(es.z)
        assert amp<a('.05')
        U=t*freq
        E=U.z+ball(2*amp)
        for _ in range(12):E=U.z+ec.z*E.sin()-es.z*(1-E.cos())
        jac=1-ec.z*E.cos()+es.z*E.sin()
        assert jac>a('.94')
        E=Jet(E,(U.d+ec.d*E.sin()-es.d*(1-E.cos()))/jac)
        f=1-(1-E.cos())/(B*R)
        g=t-(E-E.sin())/freq
        X=f*x+g*v;Y=f*y+g*w
        assert X.z*x.z+Y.z*y.z>0
        R2=X.z*X.z+Y.z*Y.z
        assert R2>a('.8')
        derivative=((X.z*Y.d-Y.z*X.d)/R2+ell*self.g.d)/tp
        # Kepler comparison, valid in either time direction. Use the exact
        # actual knot errors as fixed independent constants along this path.
        l=h['lo'];b=h['hi']
        eps=a(h['accel']-1/l**2)
        assert eps>0 and h['Khi']*F('1.05')/l**2<F('1.3')
        rho=l-F('.015')
        L=a(2/rho**3);v0=a(THM['field']['pn0'])
        tmax=abs(t.z).upper()
        m=tmax*L.sqrt()
        disp=eps*(m.cosh()-1)/L+v0*m.sinh()/L.sqrt()
        assert abs(disp)<a(l-rho)
        err=(abs(disp)/a(l)).asin()/tp
        assert err<a('.001')
        distance=R2.sqrt()+ball(abs(disp))
        # Angular momentum from the proxy at the shooting knot and the torque.
        K=x.z*w.z-y.z*v.z+ball(a(b)*(v0+eps*tmax))
        assert K>0 and distance>0
        rate=self.T.z*K/(tp*distance*distance)
        return derivative,abs(err).upper(),rate,distance
    def line(self,bar,datum,psi):
        i,n,date=datum
        d=self.geo[0]
        h=d['kin'][i];event=d['event'][i]
        sign=bar['sign']
        target=psi+n+bar['K'][i]
        gain=self.gcenter[i]
        u=middle((a(target)-sign*self.guess(i,F(0)))/gain)
        for _ in range(3):u-=middle((sign*self.guess(i,sign*u)-a(target))/gain)
        C=sign*self.guess(i,sign*u)-a(target)
        D,err,H,R=self.local(i,sign*u)
        D=sign*D
        f0,df=middle(C),middle(D)
        ds=halfwidth(self.range_s)
        error=abs(C-a(f0))+a(ds)*abs(D-a(df))+err+a(event['half_turns'])
        # Return the box before evaluating the mean-speed inequality.
        return dict(i=i,n=n,date=date,u=u,f0=f0,df=df,error=up(error,Q),
                     H=H,R=R,ds=ds,base=psi)
    def affine(self,line,psi,scale_upper):
        i=line['i'];k=self.geo[0]
        h=k['kin'][i];ev=k['event'][i]
        center=halfway(psi)
        v=line['f0']+line['base']-center
        m=line['df'];ds=line['ds']
        budget=abs(v)+abs(m)*ds+halfwidth(psi)
        err=line['error']
        speed_min=a(150*h['omega'])/self.tp
        delta=a(budget+err)/speed_min
        assert delta<a('.08')
        seconds=a(h['angular_accel']*151**2)/self.tp
        speed=line['H']+ball(seconds*delta/2)
        assert speed>0
        inv=1/speed
        b=middle(inv)
        bErr=abs(inv-a(b))
        # Signed propagation delay in units of a return. R here is the
        # simultaneous reference radius at u*, before the event displacement.
        R=line['R']+ball(151*a(h['radial'])*delta)
        eta=a(LAM).sqrt()
        delta0=a(F('1e-6')+k['star']['position'])
        f=a(1-F('.0114')**2)*(1-a(ev['angular_window'])**2/2)
        l0=down(eta*(f*R-delta0)/self.T.z,Q)
        l1=up(eta*(R+delta0)/self.T.z,Q)
        assert 0<l0<=l1
        l=(l0+l1)/2
        rem=up(a(scale_upper)*(a((l1-l0)/2)+a(budget)*bErr+a(err)*(a(b)+bErr)),10**7)
        coef=(line['u']-l-b*v,b,-b*m)
        cuts=tuple(lower(x,Q) for x in coef)
        loss=ceil(scale_upper*(abs(coef[0]-cuts[0])+halfwidth(psi)*abs(coef[1]-cuts[1])+
                       ds*abs(coef[2]-cuts[2])),10**7)
        return (*cuts,rem+loss,line['date'])
def enclosure(geo,base,range_s=None,psi=None):
    if range_s is None:range_s=base['s']
    if psi is None:psi=base['psi']
    engine=Kernel(range_s,geo)
    inputs=[engine.line(base,datum,halfway(psi)) for datum in geo[1]]
    def form(section):
        assert psi[0]<=section[0]<=section[1]<=psi[1]
        return [engine.affine(l,section,base['clock'][1]) for l in inputs]
    return form

if __name__=='__main__':
    ge=geometry()
    problem0=problem(32,ge)
    print(problem0)
    b=Kernel(problem0['s'],ge)
    for i in range(7):
        datum=next(q for q in ge[1] if q[0]==i)
        z=b.line(problem0,datum,halfway(problem0['psi']))
        print(P[i],float(z['u']),float(z['df']),float(z['error']),[float(t) for t in b.affine(z,problem0['psi'],problem0['clock'][1])])
