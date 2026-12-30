"""After-opening optimizer diagnosis on one flagged visit. The score is not changed."""
from pathlib import Path
import sys,os
for k in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'photometry'))
import reduce as reg
import numpy as np
from scipy.optimize import least_squares
TAG='jw09256-o007'
def inputs():
    assert reg.sha(ROOT/'photometry/reduce.py')=='b5a58b822bc711d13b617096a9bcf9389dc326df68ac95c9ed79393267ad8e92'
    result={}
    for name,p,h in [('apple','results/photometry.json','aa953b5eef75fda36b27781fc2175ac70959ded3d50aeaf0655832bec472ec99'),
                     ('win','checks/measurement-win.json','e904282475e5e637e9e185341c0fafefb3be4a110be81ff6eeea453a949dde8f')]:
        assert reg.sha(ROOT/p)==h
        row=reg.read(ROOT/p)[TAG]['primary']
        assert set(row['events'])==set('bced') and row['bins']==2461
        result[name]=row
    return result
def capture():
    # Capture the inputs to the published software's optimizer only,
    # leaving the function, arguments and returned results untouched.
    result={}
    def audit(fun,x,jac,bounds,**kw):
        solution=least_squares(fun,x,jac=jac,bounds=bounds,**kw)
        result.update(fun=fun,init=x,jac=jac,lo=bounds[0],hi=bounds[1],answer=solution)
        return solution
    assert reg.least_squares is least_squares
    try:
        reg.least_squares=audit
        fit=reg.reduce(TAG)
    finally:reg.least_squares=least_squares
    def extract(f):
        return {k:v.cell_contents for k,v in zip(f.__code__.co_freevars,f.__closure__,strict=True)}
    ctx=extract(result['fun'])
    result.update(ctx)
    assert ''.join(ctx['planets'])=='bced' and ctx['soft']==1.45
    result['splines']=[extract(ctx['profiles'][p])['value'] for p in ctx['planets']]
    return result
def grad(q,r):
    n=r['n'];B=r['B'];t=r['t']
    raw=B@q[:n]-r['y']
    s=r['soft'];sig=r['sigma']
    J=np.zeros((len(raw),len(q)))
    J[:,:n]=B
    R=np.diff(np.eye(n),axis=0,n=2)/.33
    H=np.zeros((len(q),len(q)))
    H[:n,:n]=R.T@R
    prior=np.zeros_like(q)
    prior[:n]=H[:n,:n]@q[:n]
    C=.5*np.linalg.norm(R@q[:n])**2
    second=[]
    near=100
    for i,p in enumerate(r['planets']):
        k=n+i*3
        a,d,w=q[k:k+3]
        v,l=reg.shape[p][:2]
        C+=.5*(((d-1.06*v)/.7)**2+((w-l)/1.1)**2)
        H[k+1,k+1]=1/.7**2;H[k+2,k+2]=1/1.1**2
        prior[k+1:k+3]=[(d-1.06*v)/.7**2,(w-l)/1.1**2]
        z=(t-a)/w
        S=r['profiles'][p]
        h=S(z);u=S(z,1);j=S(z,2)
        near=min(near,min(abs(z*2000-np.rint(z*2000))[abs(z)<.75]))
        raw-=d*h
        J[:,k:k+3]=np.stack([d*u/w,-h,d*z*u/w],axis=1)
        second.extend([(k,k,-d*j/w**2),(k,k+1,u/w),(k,k+2,-d*(u+z*j)/w**2),
                       (k+1,k+2,z*u/w),(k+2,k+2,-d*z*(2*u+z*j)/w**2)])
    h=np.sqrt(1+(raw/(sig*s))**2)
    C+=s*s*np.sum(h-1)
    main=raw/(sig*sig*h)
    g=J.T@main+prior
    H+=J.T@(J*(1/(sig*sig*h**3))[:,None])
    for a,b,h2 in second:
        z=np.dot(main,h2)
        H[a,b]+=z
        if a!=b:H[b,a]+=z
    y=r['fun'](q)
    assert abs(.5*y@y-C)<1e-7 and np.max(abs(g-r['jac'](q).T@y))<1e-7
    return C,g,H,near
def investigate():
    sources=inputs()
    r=capture()
    x=r['answer']
    n=r['n']
    print(n,r['sigma'],x.message,x.cost,x.optimality,x.active_mask,flush=True)
    res={}
    for label,a in sources.items():
        q=x.x.copy()
        q[n:]=[a['events'][p][k] for p in 'bced' for k in ('minutes','depth_ppt','chord_minutes')]
        fun=r['fun'];jac=r['jac']
        ans=least_squares(lambda b:fun(np.r_[b,q[n:]]),q[:n],jac=lambda b:jac(np.r_[b,q[n:]])[:,:n],bounds=(r['lo'][:n],r['hi'][:n]),
                          xtol=1e-13,ftol=1e-14,gtol=1e-13,max_nfev=500)
        q[:n]=ans.x
        print(label,'profiled',ans.cost,'baseline',min(q[:n]),max(q[:n]))
        for t in range(4):
            if t==1:
                s=least_squares(fun,q,jac=jac,bounds=(r['lo'],r['hi']),xtol=1e-14,ftol=5e-15,gtol=1e-13,max_nfev=1000)
                print('converged',s.nfev,s.success,s.active_mask)
                q=s.x
            C,g,H,near=grad(q,r)
            lam=np.linalg.eigvalsh(H)
            step=np.linalg.solve(H,g)
            print(label,t,'cost',C,'grad',max(abs(g)),'curvature',lam[0],lam[-1],'step',max(abs(step)),'knot',near,'b/e',q[n],q[n+6],flush=True)
            if t>0:q=q-step
        res[label]=q.copy()
    print('separation', (res['win'][n::3]-res['apple'][n::3])*60)
    return res

def packed(r):
    # The binary64 arguments that determine the real objective on each
    # polynomial piece. Store all values as hexadecimal significands.
    def array(a):
        assert np.all(np.isfinite(a))
        return [float(x).hex() for x in np.asarray(a).ravel()]
    x=r['splines'][0].x
    assert all(np.array_equal(s.x,x) and s.c.shape==(4,3000) for s in r['splines'])
    assert x[0]==-.75 and x[-1]==.75 and len(x)==3001
    assert r['n']==37 and r['B'].shape==(2461,37) and r['sigma']>.1
    assert not r['alt'] and r['soft']==1.45
    data=dict(tag=TAG,order='bced',x=array(x),t=array(r['t']),y=array(r['y']),B=array(r['B']),
        splines={p:array(s.c) for p,s in zip('bced',r['splines'])},bounds=[array(a) for a in (r['lo'],r['hi'])],
        scales=array([r['sigma'],r['soft'],.33,.7,1.1]),
        centers=array([(d*1.06,q) for d,q in [reg.shape[p][:2] for p in 'bced']]))
    return data
def capture_arrays(create=False):
    import gzip,json,hashlib
    src=inputs()
    name='apple' if sys.platform=='darwin' else 'win' if sys.platform=='win32' else 'check'
    r=capture()
    n=r['n']
    if name!='check':
        old=src[name]['events']
        for p,q in zip(r['planets'],r['answer'].x[n::3]):
            assert abs(q-old[p]['minutes'])*60<.25
    data=packed(r)
    raw=json.dumps(data,sort_keys=True,separators=(',',':')).encode('ascii')
    print('Objective coefficient file',name,len(raw),hashlib.sha256(raw).hexdigest(),flush=True)
    dst=ROOT/'results'/('visit007-'+name+'.gz')
    if create:
        assert name!='check'
        with dst.open('xb') as f:f.write(gzip.compress(raw,compresslevel=6,mtime=0))
    if dst.exists() and gzip.decompress(dst.read_bytes())==raw:
        print('Matching binary64 arrays',name,flush=True)
    else:
        raise AssertionError('Array bytes depend on this platform. Compare the archived files with the arithmetic replay.')
if __name__=='__main__':
    if sys.argv[1:] in (['--arrays'],['--save-arrays']):
        capture_arrays('--save-arrays' in sys.argv)
    else:
        assert sys.argv[1:] in ([],['--seeds'])
        q=investigate()
        if '--seeds' in sys.argv:
            import json
            with (ROOT/'checks/visit007-start.json').open('xb') as out:
                out.write((json.dumps({k:list(map(float,v)) for k,v in q.items()},sort_keys=True,indent=1)+'\n').encode())

