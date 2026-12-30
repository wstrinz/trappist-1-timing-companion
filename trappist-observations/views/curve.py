"""Rigorous, continuous, unwrapped longitude bounds between signed flow knots."""
from pathlib import Path
import sys,struct
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'validation'))
import bands as bd
from initial import *
sys.path.insert(0,str(BASE/'checks'))
import reorient as sight
from reorient import F,lower,ceil,span
from math import isqrt
if not __debug__:raise RuntimeError('Assertions required')
D=10**8
L=10**10
G=10**16
LO=F('6.283185307179586')
HI=F('6.283185307179587')
V=F('1.26')
ERR=F('0.006')
EPSXY=F(2,D)
DISK=F('.060')
assert a(LO)<2*A.pi()<a(HI)
assert 2*(F(1,D)+F('1e-10'))**2<EPSXY**2
def read(name):return json.loads((BASE/'results'/(name+'.json')).read_bytes())
def paths(name):
    if name=='joint':
        return {side:BASE/'joint'/('refined-'+side+'.txt') for side in ('back','forward')}
    assert name in SUBJECT
    return {side:BASE/'views'/(name+'-'+side+'.txt') for side in ('back','forward')}
def xy(src):return src.with_suffix(src.suffix+'.xy')
def data(name,check_hash=True):
    files=paths(name)
    if name=='joint':
        obj=read('joint-input');f=BASE/'joint/state.txt'
        assert sha256(f.read_bytes()).hexdigest()==obj['input_sha256']
        x=list(map(F,f.read_text().split()))
        nominal=F(read('joint')['initial'])
    else:
        x,_,_=input42(False,name)
        nominal=F(read('bands-'+name)['initial'])
    limits=sight.global_caps(x)
    # Even when the planet emits at a closed endpoint, the corresponding
    # stellar emission and the short derivative comparison must exist.
    tau=F('.0017')
    assert observer()['star_leg']<tau
    assert F('.875')-V*tau-F('1e-8')>F('.87')
    assert F('5.79')+V*tau+F('1e-8')<F('5.8')
    assert F('.225')-2*V*tau-F('2e-8')>F('.22')
    assert F('1.24')+5*tau+F('1e-8')<F('1.25') and 13600+tau<15000
    first=winding(x)
    assert limits['force_error']<ERR and limits['angular_cap']==F('1.45')
    old=read('joint-mesh' if name=='joint' else 'sky-mesh-'+name) if check_hash else None
    table=[];counts={};sources={};crossings=[]
    for side,f in files.items():
        signed=f if name=='joint' else BASE/'validation'/(name+'-v2-'+side+'.txt')
        h,stats,blocks=bd.prepare(signed)
        assert abs(h)==F(1,8) and stats['steps']*h==(-2400 if side=='back' else 10000 if name=='joint' else 13600)
        stamp=sha256(signed.read_bytes()).hexdigest()
        if old:
            rec=old['arcs'][side]
            if name=='joint':assert stamp==rec['meridians']['stream']
            else:
                assert rec['reference']==stamp and rec['stream']==sha256(f.read_bytes()).hexdigest()
                assert F(rec['joint_bound'])<F(rec['reserve'])<=F('1e-11')
                assert 2*(F(rec['max_knot'])+F(1,D))**2<EPSXY**2
            assert F(old['old_radius'])==nominal
            assert F(old['radius'])>=nominal
        z=bd.carry(blocks,h,nominal)
        assert z['knots']<=F('1e-10') and z['continuous']<F('2e-10')
        rows=xy(f).read_bytes()
        assert len(rows)==56*(1+stats['steps'])
        if old:assert sha256(rows).hexdigest()==old['xy'][side]
        seq=list(struct.iter_unpack('<14i',rows))
        assert all(abs(F(a0,D)-b)<F(1,D) for a0,b in zip(seq[0],
            [p for j,p in enumerate(x[:21]) if j%3!=2],strict=True))
        if side=='back':table=seq[::-1]
        else:
            assert table[-1]==seq[0]
            table.extend(seq[1:])
        counts[side]=stats['steps']
        sources[side]=dict(signed=stamp,grid=sha256(rows).hexdigest())
        step,tail,events=bd.read_stream(signed)
        for i,n,k,t,*_ in events:
            j=first[i]+n if h>0 else first[i]-1-n
            crossings.append((i,j,h*(k+t)))
    return dict(first=first,n=counts,raw=nominal,step=abs(h),sources=sources),table,crossings

def geometry(xs,ys,h):
    # No floating locations. Work with enclosing integer radii, planar
    # cross products and radial increments on the whole time grid.
    radii=[isqrt(x*x+y*y) for x,y in zip(xs,ys,strict=True)]
    area=[xs[i]*ys[i+1]-ys[i]*xs[i+1] for i in range(len(xs)-1)]
    assert min(area)>0 and len(area)>0
    lower0=F(min(radii)-2,D)
    upper0=F(max(radii)+3,D)
    jump=F(5+max(abs(radii[i]-radii[i+1]) for i in range(len(area))),D)
    # Chord, then improved radial interpolation using angular momentum.
    assert lower0>F('.8699') and upper0<F('5.8')
    root=isqrt(int((lower0**2-(V*h)**2/4)*G**2))
    l=F(root,G)-F('1.34')*h*h/8
    u=upper0+F('1.34')*h*h/8
    assert l>F('.86') and u<F('5.9')
    for _ in range(4):
        acc=min(F('1.34'),1/l**2+ERR)
        cost=(2*u+EPSXY)*EPSXY/h+V*acc*h*h/6+u*ERR*h/2
        mn=lower(F(min(area),D*D)/h-cost,G)
        mx=ceil(F(max(area),D*D)/h+cost,G)
        assert mn>F('.6289')
        # K^2/r^3 - r/(r^2+z^2)^(3/2), with the planar central
        # correction from |z| <= 1e-8 separately charged.
        assert F(3,2)*F('1e-16')/l**4<F('1e-14')
        acc_r=ceil(max(abs(mn**2-u),abs(mx**2-l))/l**3+ERR+F('1e-14'),G)
        l=max(l,lower(lower0-acc_r*h*h/8,G))
        u=min(u,ceil(upper0+acc_r*h*h/8,G))
    speed=ceil(jump/h+acc_r*h/2,G)
    omega=lower(mn/u**2/HI,G),ceil(mx/l**2/LO,G)
    second=ceil((ERR/l+2*mx*speed/l**3)/LO,G)
    # Changes in the Euclidean direction by an angle alpha require at least
    # rho*sin(alpha) of displacement. Check a simple common per-node bound.
    alpha=F('3e-8')
    assert l*(alpha-alpha**3/6)>EPSXY
    err=ceil(alpha/LO+F(2,L)+second*h*h/8,G)
    assert F(0)<omega[0]<omega[1]<F('.24') and err<F('.001')
    return dict(rho=[l,u],K=[mn,mx],radial_speed=speed,radial_acc=acc_r,rate=omega,
        second=second,error=err,position_step=jump,cross=[min(area),max(area)])

def minimum(g,nu):
    l,u=g['rho']
    assert 0<nu<F('.012')
    z=min(DISK,nu*u+F('1e-6'))
    y=DISK+F('1e-6')
    for _ in range(3):
        # Bound simultaneous horizontal displacement at an extremum,
        # including retarded displacement on the right at each iteration.
        r=g['radial_speed']+V*y/l
        dz=F('1e-8')+F('5e-6')+F('2e-6')+nu*r
        v=(g['K'][0]-y*V)/u-F('2e-6')
        assert v>F('.09')
        y=min(y,ceil(z*dz/v+F('5e-7'),G))
    # Necessity at every visible stationary event on that revolution.
    angle=ceil(y/(l*(1-F('.070')**2/6)*LO),G)
    assert angle<F('.001')
    e=F('5e-7')
    assert (l-e)**2-DISK**2>(l-F('.006'))**2
    eta=tuple(map(F,pair(a(LAM).sqrt(),10**19)))
    delay=span(eta[0]*(l-F('.008')),eta[1]*(u+F('.003')))
    return dict(angle=angle,delay=delay,perp=lower(v,G),sky_y=ceil(y,G),radial=ceil(r,G))

class Phase:
    def __init__(self,xs,ys,g,h,j0,n):
        assert h==F(1,8) and g['rate'][1]*h<F('.04')
        assert len(xs)==len(ys)>j0
        # Integer turns anchored at t=0. Each display location is enclosed
        # within two ticks before allowing for uncertainty in the xy data.
        prev=0;angle=[];turn=A(L)/(2*A.pi())
        for i,(x,y) in enumerate(zip(xs,ys,strict=True)):
            q=A.atan2(A(y),A(x))*turn
            m=int(q.mid().floor().unique_fmpz())
            assert abs(q-m)<2
            if i:
                m+=((prev-m+L//2)//L)*L
                assert 0<m-prev<L//20
            angle.append(m)
            prev=m
        move=n*L-angle[j0]-L+angle[j0]%L
        assert move%L==0
        angle=[v+move for v in angle]
        assert (n-1)*L+1000<angle[j0]<n*L-1000
        self.angle=angle;self.j0=j0;self.err=g['error']
        self.xs=xs;self.ys=ys;self.g=g
        self.epoch=F(angle[j0],L)
        self.low=-j0*h;self.high=(len(angle)-j0-1)*h
        num=angle[-1]-angle[0]
        self.mean=F(num,L*(len(angle)-1))/h
        assert g['rate'][0]<self.mean<g['rate'][1]
        z=[(v-angle[j0])*(len(angle)-1)-num*(i-j0) for i,v in enumerate(angle)]
        a,b=min(z),max(z)
        grid=L*(len(angle)-1)
        self.offset=lower(F(a,grid)-self.err,G),ceil(F(b,grid)+self.err,G)
    def value(self,t):
        assert self.low<=t<=self.high
        pos=8*t+self.j0
        i=min(int(pos//1),len(self.angle)-2)
        s=pos-i
        assert 0<=s<=1
        return F(self.angle[i],L)+F(self.angle[i+1]-self.angle[i],L)*s

def build(name,check_hash=True):
    ctx.prec=128
    cfg,tab,records=data(name,check_hash)
    h=cfg['step']
    g={};curves={}
    for i,p in enumerate(P):
        xs,ys=[[s[2*i+j] for s in tab] for j in (0,1)]
        g[p]=geometry(xs,ys,h)
        f=Phase(xs,ys,g[p],h,cfg['n']['back'],cfg['first'][i])
        misses=[abs(f.value(t)-n) for j,n,t in records if i==j]
        assert len(misses)>100 and max(misses)<f.err+F('1e-8')
        g[p].update(epoch=f.epoch,mean=f.mean,offset=f.offset,passages=len(misses),meridian_error=ceil(max(misses),G))
        curves[p]=f
        print(name,p,'rate',list(map(float,g[p]['rate'])),'offset',list(map(float,f.offset)),
              'error (s)',float(f.err/f.mean*21000),'passages',len(misses),flush=True)
    nu=ceil((DISK+F('1e-6'))/g['h']['rho'][0],G)
    for p in P:g[p].update(minimum(g[p],nu))
    perturbations(g)
    cfg.update(nu=nu,geometry=g)
    return cfg,curves

def perturbations(g):
    # Additional continuous force bounds for interpolation on one step.
    # This PN envelope uses only the common geometry and mass ratios.
    pn=rf.pn_caps(MASSES,LAM,[F('.87')]*7,[[F('.22')]*7 for _ in P],[F('1.25')]*7,F(0))
    common=pn[0]+5*pn[1]+sum(m/g[p]['rho'][0]**2 for m,p in zip(MASSES,P,strict=True))
    for p in P:
        l,u=g[p]['rho']
        delta=common
        for m,q in zip(MASSES,P,strict=True):
            if q==p:continue
            ll,uu=g[q]['rho']
            delta+=m/max(F('.22'),l-uu,ll-u)**2
        g[p]['force']=min(ERR,ceil(delta,G))
