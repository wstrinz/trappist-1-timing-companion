"""Affine timing enclosures from a continuous graph defect in time and mass."""
from clock_dual import *
sys.path.insert(0,str(BASE/'validation'))
import surface as sf
from bounds import CONE
DISP=F('6.10e-7')
OUT=F('.0114')
INNER=F('.0085')
TURN=72*sf.N
# idx[m][t] denotes mass degree m and local time degree t.
idx=[[((m+t)*(m+t+1))//2+m for t in range(sf.D-m+1)] for m in range(sf.D+1)]
def refine(kin,event,nu):
    out=[]
    for k,x in zip(kin,event,strict=True):
        # Refine the small-tilt bound after locating the root.
        p,v=x['sky_error'],x['velocity_error']
        b=x['angular_window']
        X=lower(k['Klo']/k['hi']*(1-b*b/2)-k['radial']*b-v,Q)
        Y=nu*k['hi']+p
        Yp=nu*(k['radial']+k['V']*b)+v
        R=ceil((p+Y*Yp/X)/(k['lo']*(1-CONE*CONE/6)),Q)+F(1,Q)
        assert X>0 and 0<R<b<CONE
        assert (k['lo']*R*(1-CONE*CONE/6)-p)*X>Y*Yp
        out.append(dict(x,angular_window=R,half_turns=up(a(R)/(2*A.pi()),Q),
                        refined_X=X,refined_Y=Y,refined_Yp=Yp))
    return out
def setup():
    z,obs,w=geometry()
    info,data=sf.metadata()
    assert sys.byteorder=='little'
    assert F(z['flights']['cartesian'])<DISP
    kin=z['kin'];star=z['star']
    out=apparent(kin,star,OUT,DISP,False)
    assert kin[6]['lo']*OUT-out[6]['sky_error']>F('.060')
    return (dict(z,local=refine(kin,out,OUT),inside=refine(kin,apparent(kin,star,INNER,DISP),INNER),
                 chart=info,tape=memoryview(data).cast('q')),obs,w)

def at(values,x):
    y=values[-1]
    for u in reversed(values[:-1]):y=y*x+u
    return y

def coord_coeff(K,r,i,t):
    pos=(r*28+i)*sf.L
    c=K[pos:pos+sf.L]
    value=[];slope=[]
    for row in idx:
        y=A(c[row[-1]]);d=A(0)
        for j in reversed(row[:-1]):
            d=d*t+y
            y=y*t+c[j]
        value.append(y/sf.S);slope.append(d/sf.S)
    return value,slope
def sample(e,i,u):
    m=int(u*TURN//1)
    t=a(u*TURN-m)
    assert t>=0 and t<1
    ell,r=divmod(m,TURN)
    x,xu=coord_coeff(e,r,2*i,t)
    y,yu=coord_coeff(e,r,2*i+1,t)
    return x,y,xu,yu,ell
def value(p,x):
    y=p[-1];d=A(0)
    for j in reversed(p[:-1]):
        d=d*x+y
        y=y*x+j
    return Jet(y,d)

class Surface(Kernel):
    def __init__(self,range_s,geo):
        super().__init__(range_s,geo)
        profile=geo[0]['chart']
        assert profile['continuous']<F('1e-7')
        self.e=a(profile['continuous'])
        self.defect=a(profile['defect'])
        self.tape=geo[0]['tape']
        self.nu=OUT
        self.initial={}
        for i in range(7):
            x=horner(2*i,self.mid);y=horner(2*i+1,self.mid)
            az=A.atan2(y,x)/self.tp
            assert az.rad()<a('.001')
            self.initial[i]=(x,y,az)
    def position_angle(self,i,u,z,x,y):
        # Anchor the winding by the independent continuous longitude bound.
        q,r,az=self.initial[i]
        turns=self.gcenter[i]*a(u)
        th=turns*self.tp
        c=th.cos();s=th.sin()
        X=x*c+y*s;Y=y*c-x*s
        dot=q*X+r*Y
        assert dot>0
        delta=((q*Y-r*X)/dot).atan()
        assert abs(delta)<a('.06')
        return az+turns+delta/self.tp
    def guess(self,i,u):
        p=sample(self.tape,i,u)
        x=at(p[0],self.mid);y=at(p[1],self.mid)
        # Axial rotation is applied once per full, signed return.
        ell=p[-1]
        return self.position_angle(i,u-F(ell),self.mid,x,y)+self.gcenter[i]*ell
    def local(self,i,u):
        d=self.geo[0];caps=d['kin'][i]
        px,py,pu,pv,ell=sample(self.tape,i,u)
        x,y,U,V=[value(c,self.z) for c in [px,py,pu,pv]]
        # Differentiate only the integer polynomials and the polynomial part
        # of the closure. The error in the true map is charged pointwise.
        r=x*x+y*y
        assert r.z>a('.9')
        slope=((x.z*y.d-y.z*x.d)/r.z+ell*self.g.d)/self.tp
        l=a(caps['lo'])
        angle_error=(self.e/l).asin()/self.tp+abs(ell)*a(EPS)/self.tp
        v=(x*V-y*U)/r
        radius=r.sqrt()
        x0,y0,u0,v0=[at(c,self.mid) for c in (px,py,pu,pv)]
        rho=x0*x0+y0*y0
        half=a(halfwidth(self.range_s))
        R=rho.sqrt()+ball(self.e+half*abs(radius.d))
        H=(x0*v0-y0*u0)/rho
        loss=a(151)*a(caps['V'])*self.e/(l*(l-self.e))
        loss+=(a(151)*a('2.1')*self.e+TURN*self.defect)/(l-self.e)
        rate=((H+ball(half*abs(v.d)))*TURN+ball(loss))/self.tp
        assert R>0 and rate>0
        return slope,angle_error,rate,R
    def line(self,bar,datum,psi,inside=False):
        i,n,date=datum
        d=self.geo[0]
        event=d['inside' if inside else 'local'][i]
        sign=bar['sign']
        target=psi+n+bar['K'][i]
        gain=self.gcenter[i]
        u=middle((a(target)-sign*self.initial[i][2])/gain)
        for _ in range(3):u-=middle((sign*self.guess(i,sign*u)-a(target))/gain)
        C=sign*self.guess(i,sign*u)-a(target)
        D,err,H,R=self.local(i,sign*u)
        D=sign*D
        f0,df=middle(C),middle(D)
        ds=halfwidth(self.range_s)
        error=abs(C-a(f0))+a(ds)*abs(D-a(df))+err+a(event['half_turns'])
        return dict(i=i,n=n,date=date,u=u,f0=f0,df=df,error=up(error,Q),
                     H=H,R=R,ds=ds,base=psi)
    def precise(self,bar,trial,datum):
        i,n,t=datum;d=self.geo[0]
        event=d['inside'][i];sign=bar['sign'];h=d['kin'][i]
        s=F(trial['s']);az=F(trial['psi']);S=F(trial['S'])*DAY;O=(F(trial['epoch'])-8000)*DAY
        assert s==self.range_s[0]==self.range_s[1]
        assert sign==-1 and 35*DAY<=S<=37*DAY
        p=self.line(bar,datum,az,inside=True)
        u=p['u']
        w=up(a(abs(p['f0'])+p['error'])*self.tp/a(h['omega']*150),Q)+F('1e-12')
        assert 151*(abs(u)+w)<18500
        target=a(az+n+bar['K'][i])
        def test(v):
            p=sign*self.guess(i,sign*v)-target
            return p+ball((self.e/a(h['lo'])).asin()/self.tp)
        lo,hi=test(u-w),test(u+w)
        A0=a(event['half_turns'])
        assert lo< -A0 and hi>A0 and max(abs(lo),abs(hi))*self.tp<a('.075')
        r=p['R']+ball(a(151*h['radial']*w))
        c=(1-a(INNER)**2).sqrt()*(1-a(event['angular_window'])**2/2)
        pos=a(d['star']['position']+DISP)
        near=down(a(LAM).sqrt()*(r*c-pos)/self.T.z,Q)
        far=up(a(LAM).sqrt()*(r+pos)/self.T.z,Q)
        assert 0<near<far
        first=O+S*(u-w-far);last=O+S*(u+w-near)
        return dict(key=P[i]+str(n),planet=P[i],epoch=n,returns=[u-w,u+w],
              signs=[pair(lo,Q),pair(hi,Q)],angular=event['half_turns'],
              turns=n+bar['K'][i]+az//1,delays=[near,far],
              observation_s=t,arrival_s=[lower(first,10**9),ceil(last,10**9)],
              residual_s=[lower(first-t,10**9),ceil(last-t,10**9)])
def linear(geo,d,s,psi):
    kernel=Surface(s,geo)
    center=halfway(psi)
    return [kernel.affine(kernel.line(d,k,center),psi,d['clock'][1]) for k in geo[1]]
def attainable(geo,trial):
    assert set(trial)=={'s','psi','S','epoch'} and all(type(z)==str for z in trial.values())
    s=F(trial['s'])
    assert -1<=s<=1
    q=min(63,(s+1)*32//1)
    d=problem(q,geo)
    engine=Surface((s,s),geo)
    roots=[engine.precise(d,trial,r) for r in geo[1]]
    keyed={v['key']:v for v in roots}
    assert len(keyed)==157
    costs=[max(map(abs,w['residual_s'])) for w in roots]
    rms=sqrt_lower(sum(c*c for c in costs)/len(costs))+F(1,10**6)
    return dict(trial=trial,orientation=d['sign'],psi=F(trial['psi'])%1,roots=keyed,
                rms=rms,peak=ceil(max(costs)),widest_s=ceil(max(
                v['arrival_s'][1]-v['arrival_s'][0] for v in roots)))
if __name__=='__main__':
    geo=setup()
    s=F('.19')
    b=problem(38,geo)
    k=Surface((s,s),geo)
    trial=dict(s=s,psi=F('-53.356282'),S=F('36.1484'),epoch=F('7403.159'))
    for i in range(7):
        data=next(q for q in geo[1] if q[0]==i)
        z=k.precise(b,trial,data)
        print(z['key'],[float(a) for a in z['residual_s']])

