"""Extension of the historical 159-row joint compatibility test."""
from boot import *
from affine import *
import copy,itertools
def extra(t,k,x):
 d=copy.copy(t)
 d.o={**t.o,k:x};d.tol={**t.tol,k:box(F(450))}
 d.beta={**t.beta,k:(x-t.o[t.B])/t.duration}
 dt=div(diff(d.tol[k],t.tol[t.B]),t.unit)
 d.Delta={**t.Delta,k:plus(dt,diff(t.g[k[0]]['delay'],t.g['b']['delay']))}
 return d
def lower_bound(coeff,w,m,goal):
 rows={}
 for k,r in coeff.items():
    lo,hi=box(goal+m*w[k]) if k in w else r['tolerance']
    a,b,z,e=(r[q] for q in ('dt','slope','c','shi'))
    rows[k+'+']=([1,a,b],hi-z+e)
    rows[k+'-']=([-1,-a,-b],-lo+z+e)
 _,dual=consistent(rows)
 if not dual:return None
 charge=sum(v for k,v in dual.items() if k[:-1] in w)
 assert charge>0
 return dict(floor=goal+1/charge,weights=dual)
def run():
 q=read_input('legacy-jwst.json')['agol']
 obs={p+str(k):(F(t)*86400,F(w)*86400) for p,k,t,w in q if (p,k) in [('d',549),('f',265)]}
 assert list(obs)==['d549','f265'] and all(9800*86400<x<10200*86400 for x,y in obs.values())
 w={k:v for k,(x,v) in obs.items()}
 cfg,curves=build('joint')
 z=read('identify-joint');assert z['phase']==json.loads(json.dumps(cfg,default=str))
 cases={}
 for name in tests_for('joint'):
    t=Test(cfg['geometry'],curves,name)
    cand=t.run()
    assert z['tests'][name]==digest_record(cand)
    tests=[]
    for h in cand['remaining']:
        base,reject=enclose(t,h)
        if reject is not None:continue
        d=t
        for k,(x,r) in obs.items():d=extra(d,k,x)
        ids=[d.label(k,h['time'],h['baseline']) for k in obs]
        print(name,h['labels'],ids,flush=True)
        for vec in itertools.product(*ids):
            chart=dict(h,differences={**h['differences'],**{k:[i] for k,i in zip(obs,vec)}})
            info,no=enclose(d,chart)
            if no:tests.append(dict(vec=vec,reject=no));continue
            C=info['coefficients']
            trial={}
            for m in [0,1,3]:
                # bisection to obtain exact rational separating rows
                lo=0;hi=45000;best=None
                while hi-lo>1:
                    j=(lo+hi)//2
                    a=lower_bound(C,w,m,F(j,100))
                    if a:best=a;lo=j
                    else:hi=j
                assert best and best['floor']<450-m*max(w.values())
                trial[m]=best
            print(name,[float(q['floor']) if q else 0 for q in trial.values()],flush=True)
            tests.append(dict(vec=vec,origin=h['labels'],trial=trial))
    cases[name]=tests
 result=dict(gate=450,inputs=obs,cases=cases)
 if '--check' in sys.argv:
    assert json.loads(json.dumps(result,default=str))==json.loads((ROOT/'tight.json').read_bytes())
    print('PASS all signed supports')
 else:save('tight.json',result)
if __name__=='__main__':run()
