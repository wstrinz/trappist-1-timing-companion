from boot import *
import aliases as aa
from chart_clock import *
import warnings
targets=list(map(F,'4057.659878 4026.10 3963.00 4244.796119 4211.78 4145.76'.split()))
options=[(lag,m) for lag in (False,True) for m in (0,1,3)]
def init():
 global geo,obs,w
 geo=setup();_,obs=aa.data();w=[x[3] for x in obs]
 assert max(targets)+3*max(w)<4400
 raw=json.loads((ROOT/'aliases.json').read_bytes())
 assert raw and all(r['x']==1886 and r['y']==81 and r['sign']==-1 for r in raw)
 for r in raw:
    for key in ['psi','s','clock']:r[key]=tuple(map(F,r[key]))
 return raw
def chart(q):
 eng=Surface(q['s'],geo)
 return [eng.affine(eng.line(q,(i,n,t),halfway(q['psi'])),q['psi'],q['clock'][1]) for i,n,t,_ in obs]
def propose(q,rows,lag,m,drop=None):
 import numpy as np
 from scipy.optimize import linprog
 R=q['clock'];r=halfway(R)
 z=[[1,a,b,c,t-r*a,e+u*m if drop is None else 0] for (a,b,c,e,t),u in zip(rows,w,strict=True)]
 if lag:z.append([i-j for i,j in zip(z[8][:-1],z[7][:-1])]+[z[8][-1]+z[7][-1]])
 if drop is not None:del z[drop]
 n=len(z)
 d=np.array(z,dtype=float)
 X=d[:,:4];y=d[:,4];err=d[:,5]
 h=[float(halfwidth(R)),float(R[1]*halfwidth(q['psi'])),float(R[1]*halfwidth(q['s']))]
 with warnings.catch_warnings():
    warnings.simplefilter('ignore',category=Warning)
    p=linprog([0]*4+[1],np.column_stack((np.vstack((X,-X)),-np.ones(2*n))),np.r_[y+err,-y+err],bounds=[(None,None)]+[(-x,x) for x in h]+[(None,None)],method='highs-ds',options={'threads':1})
 assert p.success,p.message
 if drop is not None:return [F(str(x)) for x in p.x]
 v=p.ineqlin.marginals
 u=[round(float(x)*10**14) for x in v[n:]-v[:n]]
 u[0]-=sum(u[:9])
 return u
def bound(q,rows,lag,m,u):
 assert len(u)==9+lag and all(type(x)==int for x in u) and sum(u[:9])==0
 charge=sum(map(abs,u));assert charge>0
 z=u[:9]
 if lag:z[8]+=u[9];z[7]-=u[9]
 def dot(j):return sum(v*a[j] for v,a in zip(z,rows,strict=True))
 c=dot(0)-abs(dot(1))*halfwidth(q['psi'])-abs(dot(2))*halfwidth(q['s'])
 loss=sum(abs(v)*(a[3]+m*b) for v,a,b in zip(z,rows,w,strict=True))
 return (min(x*c for x in q['clock'])-dot(4)-loss)/charge
def visit(q,active,tree=None,d=0):
 rows=chart(q)
 cert={};pending=[];values={}
 for j in active:
    u=propose(q,rows,*options[j]) if tree is None else tree['u'][str(j)]
    v=bound(q,rows,*options[j],u)
    cert[str(j)]=u
    if (v<targets[j] and d<7) if tree is None else j in tree['pending']:pending.append(j)
    else:values[j]=v
 h=dict(u=cert,pending=pending)
 if pending:
    k='psi' if d%2==0 else 's';m=halfway(q[k]);h['children']=[]
    for i,I in enumerate([(q[k][0],m),(m,q[k][1])]):
        sub,v=visit(dict(q,**{k:I}),pending,None if tree is None else tree['children'][i],d+1)
        h['children'].append(sub)
        for j in pending:values[j]=min(values.get(j,v[j]),v[j])
 if tree is not None:assert h==tree
 return h,values
def run():
 qs=init()
 check='--check' in sys.argv
 old=json.loads((ROOT/'nine.json').read_bytes()) if check else None
 trees=[];tot={}
 for i,q in enumerate(qs):
    tr,v=visit(q,range(6),old['trees'][i] if check else None)
    trees.append(tr)
    print(q['cell'],len(json.dumps(tr)),[round(float(v[j]),8) for j in range(6)],flush=True)
    for j,y in v.items():tot[j]=min(y,tot.get(j,y))
 ans=dict(keys=aa.keys,trees=trees,floors=[tot[j] for j in range(6)])
 print('min',[float(x) for x in ans['floors']],flush=True)
 if check:assert ans==dict(old,floors=list(map(F,old['floors'])))
 else:save('nine.json',ans)
if __name__=='__main__':run()
