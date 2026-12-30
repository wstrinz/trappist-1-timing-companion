"""Post-fit numerical cross-check. No batman, no timing exclusion claim."""
from pathlib import Path
import os,sys,csv,json
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[key]='1'
sys.path.insert(0,'.deps')
import numpy as np
from scipy.optimize import minimize_scalar
A={35:8319.4206,58:8751.0660,74:9051.3365}
B={35:8319.4282,58:8751.06983,74:9051.3428}
def direct():
    # Circular geometry. Integrate analytically along the ordinate, then by
    # Gauss-Legendre separately on each side of the stellar/planetary chord.
    t=np.arange(0,4000,.25);u=.19;v=.36;k=.059
    d=np.sqrt(.448**2+(109**2-.448**2)*np.sin(2*np.pi*t/(18.7672745*86400))**2)
    a=d-k;b=np.maximum(a,np.minimum(1.,d+k))
    c=np.clip((1+d*d-k*k)/(2*d),a,b)
    nodes,weights=np.polynomial.legendre.leggauss(96)
    def piece(l,r):
        val=np.zeros_like(t)
        for w,z in zip(weights,nodes):
            x=(l+r)/2+(r-l)/2*z
            H=np.maximum(0.,1-x*x)
            Y=np.sqrt(np.maximum(0.,np.minimum(H,k*k-(x-d)**2)))
            mu=Y*np.sqrt(np.maximum(0,H-Y*Y))+H*np.arcsin(np.minimum(1,Y/np.sqrt(np.maximum(H,1e-20))))
            val+=w*((1-u-v)*2*Y+(u+2*v)*mu-2*v*(Y*H-Y**3/3))
        return val*(r-l)/2
    return t,(piece(a,c)+piece(c,b))*1e6/(np.pi*(1-u/3-v/6))
tx,loss=direct()
def check(v):
    rows=list(csv.DictReader(open(f'h{v}.csv')))
    get=lambda k:np.array([float(r[k]) for r in rows])
    fit=json.load(open(f'fit{v}.json'))['results']['primary']
    base=fit['mid'];tt=(get('bjd_m2450000')-base)*86400
    o=get('orbit');seq=get('seq');dur=get('EXPTIME')
    x,w=np.polynomial.legendre.leggauss(32)
    def flux(t):
        return np.interp(abs(tt[:,None]+dur[:,None]*x/2-t),tx,loss)@(w/2)
    use=(o>1)&(seq>2)
    column=get('main')
    def calc(t,first=False,tau=500):
        mask=seq>1 if first else use
        frame=column[mask]
        y=(frame/np.median(frame)-1)*1e6
        tr=flux(t)[mask]
        phase=get_elapsed[mask]/1000.
        cols=[np.ones(len(tr)),tt[mask]/10000.]
        if first:
            # Exploratory stress only. Independent first-orbit amplitude.
            cols.extend([(o[mask]==1)*np.exp(-phase*1000/tau),(o[mask]>1)*np.exp(-phase*1000/tau)])
        else:cols.extend([phase,phase**2])
        X=np.array(cols).T
        z=np.linalg.lstsq(np.column_stack([X,-tr]),y,rcond=None)[0]
        w1=y+tr*np.clip(z[-1],.5,1.5)
        res=w1-X@np.linalg.lstsq(X,w1,rcond=None)[0]
        return res@res
    get_elapsed=get('elapsed')
    def solve(first=False,tau=500):
        t=np.arange(min(tt),max(tt),30.)
        vals=np.array([calc(r,first,tau) for r in t])
        best=t[vals.argmin()]
        m=minimize_scalar(lambda r:calc(r,first,tau),bounds=(max(min(tt),best-31),min(max(tt),best+31)),method='bounded')
        return [m.fun,m.x,tau]
    s,dt,_=solve()
    n=int(np.count_nonzero(use))
    def offset(t):return (t-base)*86400
    def cost(t):return (calc(offset(t))-s)*(n-6)/s
    result=dict(independent_minus_batman_s=dt,rms=np.sqrt(s/n),A_scaled=cost(A[v]),B_scaled=cost(B[v]),
                first_fit_change=fit['mid']-base,first_ramp_trials=[])
    for tau in (150,300,450,600,750,900,1200):
        f,r,_=solve(True,tau)
        result['first_ramp_trials'].append([tau,r,np.sqrt(f/(len(rows)-4))])
    if v==74:
        lo=9051357217328383/1e12;hi=9051357496103471/1e12
        result['joint_delay_s']=[offset(t) for t in (lo,hi)]
        result['joint_scaled_sample']=[cost(t) for t in (lo,(lo+hi)/2,hi)]
    del result['first_fit_change']
    return result
out={v:check(v) for v in (35,58,74)}
Path('independent.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
for v,r in out.items():print(v,r['independent_minus_batman_s'],r['A_scaled'],r['B_scaled'],min(r['first_ramp_trials'],key=lambda x:x[-1]))
