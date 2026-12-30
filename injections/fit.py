"""Frozen common diagnostic estimator, no ephemeris used to select the time."""
from pathlib import Path
import sys,os,hashlib,csv,json,math,functools
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,'.deps')
import numpy as np,batman
from scipy.optimize import minimize_scalar
assert hashlib.sha256(Path('PROTOCOL.md').read_bytes()).hexdigest()=='03b4ce352747a5936f2b162cab9b41b07baafe298b82074933c7558f7bb0fa03'
P=18.7672745; K=.059
@functools.lru_cache(None)
def profile(a,b,ns,ex):
    q=batman.TransitParams()
    q.t0=0.;q.per=P;q.rp=K;q.a=a;q.inc=np.degrees(np.arccos(b/a));q.ecc=0.;q.w=90.
    q.u=[.19,.36];q.limb_dark='quadratic'
    # 0.25-second interpolation grid. Average by midpoint quadrature.
    t=np.arange(-4800,4800.01,.25)
    model=batman.TransitModel(q,t/86400,nthreads=1)
    loss=(1-model.light_curve(q))*1e6
    full=sum(np.interp(t+ex*((i+.5)/ns-.5),t,loss) for i in range(ns))/ns
    return t,full
def visit(v):
    rows=list(csv.DictReader(open(f'h{v}.csv')))
    col=lambda k:np.array([float(r[k]) for r in rows])
    o=col('orbit');seq=col('seq');y=col('bjd_m2450000')
    assert np.all(np.diff(y)>0) and set(o)=={1,2,3,4} and np.ptp(col('EXPTIME'))<.01
    base=math.floor(y[0]);times=(y-base)*86400
    grid=np.linspace(times[0],times[-1],int(np.ceil(np.ptp(times)/8))+1)
    ex=float(np.mean(col('EXPTIME')))
    styles={'primary':{},'small':dict(ap='small'),'column':dict(ap='column'),'plain':dict(ap='plain'),
            'cubic':dict(power=3),'quadratic':dict(trend=2),'exp':dict(ramp=True),'correlated':dict(corr=True),
            'low_b':dict(b=.394),'high_b':dict(b=.502),'short':dict(a=113),'long':dict(a=105),'fine':dict(ns=63),
            'keep1':dict(mask='keep1'),'gressier_cut':dict(mask='gr'),'gressier_exp':dict(mask='gr',ramp=True),
            'no_orbit2':dict(mask='no2')}
    def fit(ap='main',a=109,b=.448,ns=15,power=2,trend=1,ramp=False,corr=False,mask='base'):
        use=(o>1)&(seq>2)
        if mask=='keep1':use=seq>1
        if mask=='gr':use=(seq>1) if v==74 else (((o!=1)|(seq>2))&((v!=35)|(o!=2)))
        if mask=='no2':use=use&(o!=2)
        ll=times[use]; N=len(ll)
        yy=(col(ap)[use]/np.median(col(ap)[use])-1)*1e6
        phase=col('elapsed')[use]/1000
        scale=(ll-ll.mean())/1e4
        tx,fx=profile(a,b,ns,ex)
        def shapes(tt):
            return np.interp(ll[None,:]-np.atleast_1d(tt)[:,None],tx,fx)
        def setup(tau):
            X=[scale**i for i in range(trend+1)]
            X+=([np.exp(-phase*1000/tau)] if ramp else [phase**i for i in range(1,power+1)])
            X=np.array(X).T
            W=np.eye(N)
            if corr:
                C=.5*np.eye(N)+.5*np.exp(-np.abs(ll[:,None]-ll)/300)*(o[use,None]==o[None,use])
                W=np.linalg.inv(np.linalg.cholesky(C))
            Q=np.linalg.qr(W@X,mode='reduced')[0]
            M=(np.eye(N)-Q@Q.T)@W
            data=M@yy
            def ss(z,raw=False):
                F=shapes(z)
                G=F@M.T
                amp=np.clip(-(G@data)/np.maximum((G*G).sum(axis=1),1e-20),.5,1.5)
                dev=data[None,:]+amp[:,None]*G
                if raw:
                    co=np.linalg.lstsq(W@X,W@(yy+amp[0]*F[0]),rcond=None)[0]
                    residual=yy+amp[0]*F[0]-X@co
                    return float(amp[0]),residual,co
                return (dev*dev).sum(axis=1)
            return ss,N-X.shape[1]-2,float(data@data)
        funcs={tau:setup(tau) for tau in ([150,300,600,1200] if ramp else [0])}
        curves={tau:f(grid) for tau,(f,df,_) in funcs.items()}
        z=np.min(list(curves.values()),axis=0)
        modes=[]
        for tau,q in curves.items():
            f=funcs[tau][0]
            idx=np.flatnonzero((q[1:-1]<q[:-2])&(q[1:-1]<=q[2:]))+1
            for j in sorted(idx,key=lambda j:q[j])[:12]:
                res=minimize_scalar(lambda t:f(t)[0],bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':.001})
                modes.append((float(res.fun),float(res.x),tau))
            modes.extend([(q[i],grid[i],tau) for i in [0,-1]])
        best,t,tau=min(modes)
        f,df,null=funcs[tau]
        amp,res,co=f(t,True)
        good=z<=best*(1+3.84/df)
        good[abs(grid-t).argmin()]=True
        segments=np.where(np.diff(np.r_[0,good,0]))[0].reshape(-1,2)
        arms=[[float(grid[max(0,i-1)]-t),float(grid[min(j,len(grid)-1)]-t)] for i,j in segments]
        half=lambda q:P*86400/(2*np.pi)*np.arcsin(np.sqrt(((1+q)**2-b*b)/(a*a-b*b)))
        out,inn=half(K),half(-K)
        contacts=[int(np.sum((ll+ex/2>=t+i)&(ll-ex/2<=t+j))) for i,j in [(-out,-inn),(inn,out)]]
        result=dict(mid=base+t/86400,amp=amp,n=N,rms=np.sqrt(np.mean(res**2)),dof=df,tau=tau,
            profile_s=arms,span=arms[-1][1]-arms[0][0],contacts=contacts,half_duration_s=out,
            sse=best,null_sse=null,coefs=co.tolist(),modes=[[x-t,(cost-best)*df/best] for cost,x,r in sorted(modes) if cost<best*(1+16/df)][:10])
        if mask=='base' and ap=='main' and ns==15 and not (ramp or corr) and (a,b,power,trend)==(109,.448,2,1):
            result['residual_ppm']=dict(zip([r['root'] for r,u in zip(rows,use) if u],res.tolist()))
            np.savetxt(f'profile{v}.csv',np.column_stack((base+grid/86400,(z-best)*df/best)),delimiter=',',header='bjd_m2450000,scaled_delta_sse',comments='')
        return result
    out={k:fit(**s) for k,s in styles.items()}
    prim=out['primary']
    for k,d in out.items():d['shift_s']=(d['mid']-prim['mid'])*86400
    flags=[]
    if not all(prim['contacts']):flags.append('missing contact')
    if prim['span']>300:flags.append('wide profile')
    if prim['rms']>500:flags.append('rms')
    if prim['amp']<=.50001 or prim['amp']>=1.49999 or not y[0]<prim['mid']<y[-1]:flags.append('boundary')
    if max(abs(col('clock_check_s')))>.1:flags.append('clock')
    for k in ('small','column','exp','cubic','correlated','low_b','high_b','short','long','fine'):
        if abs(out[k]['shift_s'])>(5 if k=='fine' else 120):flags.append(k)
    if any(r['QUALITY'].strip() or r['EXPFLAG'].strip() not in ('NORMAL','INDETERMINATE','') for r in rows):flags.append('quality')
    if v==35:flags.append('reported c overlap orbit 2')
    Path(f'fit{v}.json').write_text(json.dumps(dict(visit=v,flags=flags,results=out),indent=1,allow_nan=False)+'\n')
    print(v,prim['mid'],prim['contacts'],prim['rms'],prim['span'],flags,flush=True)
for v in map(int,sys.argv[1:]):visit(v)
