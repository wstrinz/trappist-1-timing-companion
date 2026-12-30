"""Independent outward high-order C0 integration for full ADM 1PN."""
from pathlib import Path
import json,sys,time
from fractions import Fraction
from hashlib import sha256
from flint import arb,arb_series,ctx
F=Fraction
Z=arb(0);ONE=arb(1)
def a(x):
    f=F(x);return arb(f.numerator)/f.denominator
def ss(x,y): return [u-v for u,v in zip(x,y,strict=True)]
def aa(x,y): return [u+v for u,v in zip(x,y,strict=True)]
def sc(x,c): return [u*c for u in x]
def dot(x,y): return sum(u*v for u,v in zip(x,y,strict=True))
def f(y,m,lam):
    # Generic scalar = interval Arb or Arb time series.
    n=len(m);d=len(y)//(2*(n-1));b=(n-1)*d
    q=[[y[0]*0 for _ in range(d)]]+[y[i:i+d] for i in range(0,b,d)]
    w=[y[i:i+d] for i in range(b,2*b,d)]
    w0=[-sum(m[i+1]*w[i][j] for i in range(n-1))/m[0] for j in range(d)]
    w=[w0]+w
    U=[y[0]*0 for _ in range(n)]; pairs=[]
    for i in range(n):
        for j in range(i+1,n):
            dv=ss(q[i],q[j])
            ri=1/sum(x*x for x in dv).sqrt()
            U[i]+=m[j]*ri; U[j]+=m[i]*ri
            pairs.append((i,j,sc(dv,ri),ri))
    P=[[y[0]*0 for _ in range(d)] for _ in range(n)]
    w2=[dot(x,x) for x in w]
    V=[sc(u,1-lam*s/2) for u,s in zip(w,w2,strict=True)]
    for i,j,nij,ri in pairs:
        wi,wj=w[i],w[j]
        x,y=dot(nij,wi),dot(nij,wj)
        b=6*(w2[i]+w2[j])-14*dot(wi,wj)-2*x*y
        vec=aa(sc(ss(wi,sc(nij,x)),y),sc(ss(wj,sc(nij,y)),x))
        g=sc(aa(sc(nij,1+lam*(b/4-U[i]-U[j])),sc(vec,lam/2)),ri*ri)
        P[i]=ss(P[i],sc(g,m[j]));P[j]=aa(P[j],sc(g,m[i]))
        src=ss(ss(sc(wi,12),sc(wj,14)),sc(nij,2*y))
        dst=ss(ss(sc(wj,12),sc(wi,14)),sc(nij,2*x))
        V[i]=ss(V[i],sc(src,m[j]*lam*ri/4))
        V[j]=ss(V[j],sc(dst,m[i]*lam*ri/4))
    return [x for u in V[1:] for x in ss(u,V[0])]+[x for u in P[1:] for x in u]
def coeff(x,m,lam,n):
    # At pass k all state coefficients up through k are available.
    x=[[z] for z in x]
    for k in range(n):
        ctx.cap=k+1
        v=f([arb_series(z) for z in x],m,lam)
        for q,z in zip(x,v,strict=True):
            assert z.prec>k and z[k].is_finite(),(k,z.prec)
            q.append(z[k]/(k+1))
    return x
def hull(x,y):
    return x.union(y)
def step(x,h,m,lam,n):
    z=arb(0).union(h.upper())
    dx=f(x,m,lam)
    box=[hull(p,p+z*w)+arb(0,a('1/200').upper()) for p,w in zip(x,dx,strict=True)]
    fx=f(box,m,lam); test=[p+z*w for p,w in zip(x,fx,strict=True)]
    assert all(b.contains_interior(t) for b,t in zip(box,test,strict=True)), 'Picard inclusion'
    # f smooth throughout box. Lagrange remainder uses the order-n time jet
    # of a solution starting anywhere in the validated whole-step tube.
    X=coeff(x,m,lam,n-1); B=coeff(box,m,lam,n)
    out=[]
    for s,t in zip(X,B,strict=True):
        v=t[n]
        for c in reversed(s): v=c+h*v
        out.append(v)
    return out,box
def compare_fixture(n):
    import fixture31 as fixture
    fixture.verify()
    mu=a('1/2'); m=[mu,mu]; lam=a(fixture.lam); h=a('1/8')
    par=(F(1),F(0),F(0),fixture.w)
    conv=lambda u: [a(z)*(mu if i>=2 else ONE) for i,z in enumerate(u)]
    direct=coeff(conv(par),m,lam,n)
    assert all(direct[j][k].overlaps(conv(v)[j]) for k,v in enumerate(fixture.exactjets(par,n)) for j in range(4))
    C,S=(h*a(fixture.omega)).cos(),(h*a(fixture.omega)).sin()
    closed=fixture.rot(tuple(conv(par)),C,S)
    v=conv(par)
    for _ in range(8): v,_=step(v,h/8,m,lam,n)
    assert all(p.overlaps(q) for p,q in zip(v,closed,strict=True))
    print('binary state jets and outward endpoint passed',flush=True)
def main():
    ctx.prec=180
    if len(sys.argv)<2: raise SystemExit("usage: python pilot31.py pn-center.json [n=18] [steps=64]")
    order=int(sys.argv[2]) if len(sys.argv)>2 else 18
    k=int(sys.argv[3]) if len(sys.argv)>3 else 64
    assert 6<=order<=26 and 32<=k<=256
    compare_fixture(order)
    source=Path(sys.argv[1]).read_bytes()
    assert sha256(source).hexdigest()=='eac3d098ec9813163a0ca54936352f688477aef24a548ff74f706ca402c713f5'
    s=json.loads(source,parse_float=str)
    mass=list(map(a,"1 361/8000000 43311/1000000000 13073/1000000000 23293/1000000000 17541/500000000 44521/1000000000 10983/1000000000".split()))
    lam=a("960682505569839/12500000000000000000000")
    time0=F(s['time']); h=a(time0/F(72*k))
    first=list(map(a,s['knots'][0]))
    P=[first[i:i+2] for i in range(14,28,2)]
    x=first[:14]+[u for i in range(7) for u in ss(P[i],[sum(mass[j+1]*P[j][k] for j in range(7))/sum(mass) for k in range(2)])]
    sep=arb(10)
    for sl in range(k):
        x, tube=step(x,h,mass,lam,order)
        pts=[[Z,Z]]+[tube[i:i+2] for i in range(0,14,2)]
        for i,j in ((i,j) for i in range(8) for j in range(i+1,8)):
            dv=ss(pts[i],pts[j]); r=dot(dv,dv).sqrt().lower()
            sep=min(sep,r)
        if sl%8==0:print('step',sl+1,'width',max(float(v.rad())*2 for v in x),flush=True)
    p=[x[i:i+2] for i in range(14,28,2)]; star=[-sum(mass[j+1]*p[j][k] for j in range(7))/mass[0] for k in range(2)]
    v=x[:14]+[u for q in p for u in ss(q,star)]
    tgt=list(map(a,s['knots'][1]))
    de=[abs(u-w).upper() for u,w in zip(v,tgt,strict=True)]
    assert sep>a('0.97654')
    assert max(2*z.rad() for z in v)<a('2.343e-21') and max(de)<a('8.708e-13')
    ans=dict(order=order,slabs=k,period=str(time0),separator=str(sep),endpoint_width=max(float(z.rad())*2 for z in v),match_defect_upper=float(max(de)),end=list(map(str,v)),scope="One full point C0 matching panel only; no tangent, contraction or closure")
    Path('pn-c0-panel.json').write_text(json.dumps(ans,indent=2)+'\n')
    print(ans,flush=True)
if __name__=='__main__':
    assert __debug__
    main()
