"""GO 15304 diagnostic. No measured flux supplied to this script."""
import os,sys,time,csv,json,hashlib,gzip,importlib.metadata as meta
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.optimize import minimize_scalar,brentq
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert __debug__ and np.__version__=='1.26.4'
assert sha('INJECTION.md')=='c3e1399222a68d0315810f83c3ae640b62c2911729903fab5eb81ed001dba23c'
assert sha('cadence.csv')=='bb7df87f7bdb059072a769fb24d6159e3657008f033468df33cd27c831689e2e'
# Use archived functions verbatim and skip their top-level real-data drivers.
def extract(file,end):
 scope={};exec(Path(file).read_text().split(end)[0],scope);return scope
model=extract('fit.py','def visit(')['profile'](109,.448,15,112.007996)
ind=extract('independent.py','def check(')
centers=list(csv.DictReader(open('cadence.csv')))
assert len(centers)==14
def inputs(v):
 rows=list(csv.DictReader(open('h'+v+'.csv')))
 def get(k):return np.array([float(q[k]) for q in rows])
 o=get('orbit');seq=get('seq');u=get('elapsed');t=get('bjd_m2450000')
 assert len(o)==51 and np.all(np.diff(t)>0) and np.all(get('EXPTIME')==112.007996)
 return o,seq,u,(t-t[0])*86400,t[0]
def generate(args,t0,r,noise,idx):
 o,seq,u,t,base=args
 def curve(n):
    z,w=np.polynomial.legendre.leggauss(n);dt=112.007996*z[None,:]/2
    d=t[:,None]+dt-t0
    loss=np.interp(abs(d),ind['tx'],ind['loss'])
    A,tau=(np.where(o==1,12000,2000),np.where(o==1,600,450)) if r else (2000+0*o,300+0*o)
    ramp=A[:,None]*np.exp(-(u[:,None]+dt+112.007996/2)/tau[:,None])
    return ((1-loss*1e-6)*(1+1e-6*(200*(t[:,None]+dt-t.mean())/1e4-ramp)))@(w/2)
 f=curve(32);err=float(np.max(abs(f-curve(64)))*1e6);assert err<=1
 C=np.eye(51)
 if noise:C=.5*C+.5*np.exp(-abs(t[:,None]-t)/300)*(o[:,None]==o)
 seed=np.random.SeedSequence([15304,idx,r,noise])
 y=np.random.Generator(np.random.PCG64(seed)).standard_normal((64,51))
 return f+160e-6*y@np.linalg.cholesky(C).T,err
def recover(args,Y,keep,exp):
 o,seq,u,t,_=args
 mask=seq>1 if keep else (o>1)&(seq>2)
 tt=t[mask];ph=u[mask]/1000;N=len(tt)
 assert N==(47 if keep else 33)
 grid=np.linspace(0,t[-1],int(np.ceil(t[-1]/8))+1)
 dat=Y[:,mask];y=(dat/np.median(dat,axis=1)[:,None]-1)*1e6
 shapes=lambda x:np.interp(tt-x,*model)
 gridF=shapes(grid[:,None])
 modes=[[] for j in y];fns=[];curves=[]
 def factory(tau):
    X=[np.ones(N),(tt-tt.mean())/1e4]
    if tau:
        e=np.exp(-1000*ph/tau)
        X+=[e*(o[mask]>1)]
        if keep:X+=[e*(o[mask]==1)]
    else:X+=[ph,ph**2]
    Q=np.linalg.qr(np.array(X).T,mode='reduced')[0];M=np.eye(N)-Q@Q.T
    z=y@M;F=gridF@M
    g=z@F.T;h=np.sum(F*F,axis=1)
    amp=np.clip(-g/np.maximum(h,1e-20),.5,1.5)
    sse=np.sum(z*z,axis=1)[:,None]+amp*(2*g+amp*h)
    def f(j,x,raw=False):
        b=M@shapes(x)
        a=min(1.5,max(.5,-(z[j]@b)/max(b@b,1e-20)))
        r=z[j]+a*b
        return (r@r,a) if raw else r@r
    return sse,f,N-len(X)-2
 for tau in ([150,300,600,1200] if exp else [0]):
    curve,f,df=factory(tau);fns.append(f);curves.append(curve)
    for j,row in enumerate(curve):
        peaks=np.flatnonzero((row[1:-1]<row[:-2])&(row[1:-1]<=row[2:]))+1
        for i in sorted(peaks,key=row.__getitem__)[:12]:
            a=minimize_scalar(lambda x:f(j,x),bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':.001})
            assert a.success
            modes[j].append((a.fun,a.x,len(fns)-1))
        for x in [0.,t[-1]]:modes[j].append((f(j,x),x,len(fns)-1))
 Z=np.minimum.reduce(curves)
 result=[]
 for j,m in enumerate(modes):
    s,c,i=min(m);cut=s*(1+3.84/df);a=fns[i](j,c,True)[1]
    def loss(x):return min(f(j,x) for f in fns)-cut
    # Union of sampled components plus refined modes. Resolve crossing times.
    knots=np.r_[grid,[x for v,x,k in m if v<=cut]]
    good=np.r_[Z[j]<=cut,[True for v,x,k in m if v<=cut]].astype(bool)
    idx=np.argsort(knots);knots=knots[idx];good=good[idx]
    ends=[0.] if good[0] else []
    for l in np.flatnonzero(good[:-1]!=good[1:]):
        ends.append(brentq(loss,knots[l],knots[l+1],xtol=.0005))
    if good[-1]:ends.append(t[-1])
    pieces=list(zip(ends[::2],ends[1::2],strict=True))
    assert any(l<=c<=h for l,h in pieces)
    result.append(dict(mid=c,depth=a,edge=bool(c==0 or c==t[-1] or a==.5 or a==1.5),
           rms=np.sqrt(s/N),span=ends[-1]-ends[0],sets=pieces,cut=cut,
           modes=m,decay=[150,300,600,1200][i] if exp else 0))
 # Evaluate the profile at truth only in the scoring stage.
 def score(x):
    for j,d in enumerate(result):
        d['error']=d['mid']-x;d['contains']=bool(min(f(j,x) for f in fns)<=d['cut'])
    return result
 return score
def one(idx,r,noise):
 row=centers[2*idx];args=inputs(row['visit']);x=(float(row['bjd_tdb_minus_2450000'])-args[-1])*86400
 Y,err=generate(args,x,r,noise,idx)
 funcs=[recover(args,Y,k,e) for k in [False,True] for e in [False,True]]
 res=[f(x) for f in funcs]
 pri=res[0];ok=[not a['edge'] for a in pri]
 med=float(np.median([a['error'] for a in pri])) if all(ok) else None
 hit=sum(not a['edge'] and abs(a['error'])<=300 for a in pri)
 cov=sum(not a['edge'] and a['contains'] and a['span']<=600 for a in pri)
 shifts=[]
 for other in res[1:]:
    m=np.median([abs(a['mid']-b['mid']) if not (a['edge'] or b['edge']) else np.inf for a,b in zip(pri,other)])
    shifts.append(m if np.isfinite(m) else None)
 gate=bool(med is not None and abs(med)<=60 and hit>=61 and cov>=58 and all(a is not None and a<=120 for a in shifts))
 return dict(seed=[15304,idx,r,noise],comparison_ppm=err,truth=x,contacts=centers[2*idx:2*idx+2],
    stats=dict(accepted=gate,median=med,hits=int(hit),coverage=int(cov),edge=64-sum(ok),shifts=shifts),fits=res)
start=time.monotonic()
dest=Path('results');dest.mkdir(exist_ok=True)
state=dict(python=sys.version,software={x:meta.version(x) for x in ['numpy','scipy','batman-package']},pins={p:sha(p) for p in ['inject.py','fit.py','independent.py','INJECTION.md','cadence.csv','h58.csv','h74.csv','PROTOCOL.md']},cells={})
for j in range(28):
 if j and (time.monotonic()-start)*28/j>1120:break
 t=time.monotonic()
 result=one(j//4,j//2%2,j%2)
 path=dest/f'{j:02}.json.gz'
 with path.open('xb') as f:f.write(gzip.compress(json.dumps(result,allow_nan=False).encode(),compresslevel=2,mtime=0))
 state['cells'][j]=dict(seconds=time.monotonic()-t,hash=sha(path),**result['stats'])
 (dest/'progress.json').write_text(json.dumps(state,indent=1,allow_nan=False))
 print(j,round(time.monotonic()-t,3),result['stats'],flush=True)
