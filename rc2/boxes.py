from boot import *
import screen, aliases as aa
from chart_clock import *
import warnings
warnings.filterwarnings('ignore',message='Unrecognized options.*')
opts=[(l,m) for l in (0,1) for m in (0,1,3)]
targets=[F(x) for x in '4057.759942 4026.204769 3963.094421 4244.952268 4211.943824 4145.926937'.split()]
goals=[F(x) for x in '4057.984432 4026.429303 3967.053383 4245.139672 4212.131499 4147.511461'.split()]
def inputs():
 d,obs=aa.data()
 keys=aa.keys.copy()
 for p,n,t,w in drows():
    if p+str(n) not in keys:
        obs.append((aa.P.index(p),n,(F(t)-8000)*86400,F(w)*86400));keys.append(p+str(n))
 assert len(keys)==159
 return keys,obs
def drows():return aa.read('inputs/spitzer.json')['observations']
keys,obs=inputs()
def readqs(file,full=False):
 qlist=json.loads((ROOT/file).read_bytes())
 for q in qlist:
    for k in ['psi','s','clock']:q[k]=tuple(map(F,q[k]))
    if full:
        q['K']=q['K']+ [0,67]
        assert q['K']==[0,4,119,96,82,75,67,0,67] and q['sign']==-1
        d,_=aa.data()
        G,_,_,_=screen.cell_info(d,q['cell'])
        for i,n,t,w in obs[9:]:
            _,k,y,u=obs[i]
            alpha=aa.fs.alpha(d,i)
            B=2*max(goals)+3*(w+u)
            vals=[(t-y+e)*g/r for g in G[i] for r in q['clock'] for e in [-B,B]]
            assert list(aa.ir(min(vals)-alpha,max(vals)+alpha))==[n-k],(i,n)
 return qlist
def bar(q,j):
 i,n,t,w=obs[j]
 return (i,n+q['K'][j if j<9 else i],t)
def rows(q,idx):
 e=Surface(q['s'],geo)
 z=dict(sign=q['sign'],K=[0]*7)
 return {j:e.affine(e.line(z,bar(q,j),halfway(q['psi'])),q['psi'],q['clock'][1]) for j in idx}
def lp(q,rr,l,m,primal=False):
 import numpy as np
 from scipy.optimize import linprog
 R=q['clock'];r=halfway(R)
 z={j:[1,a,b,c,t-r*a,(0 if primal else e)+m*obs[j][3]] for j,(a,b,c,e,t) in rr.items()}
 if l:z[-1]=[a-b for a,b in zip(z[8][:-1],z[7][:-1])]+[z[8][-1]+z[7][-1]]
 n=len(z);d=np.array(list(z.values()),dtype=float)
 X=d[:,:4];y=d[:,4];err=d[:,5]
 h=[float(halfwidth(R)),float(R[1]*halfwidth(q['psi'])),float(R[1]*halfwidth(q['s']))]
 res=linprog([0]*4+[1],np.column_stack((np.vstack((X,-X)),-np.ones(2*n))),np.r_[y+err,-y+err],bounds=[(None,None)]+[(-x,x) for x in h]+[(None,None)],method='highs-ds',options={'threads':1})
 assert res.success,res.message
 if primal:return [F(str(a)) for a in res.x]
 v=res.ineqlin.marginals
 u={j:round(float(a)*10**14) for j,a in zip(z,v[n:]-v[:n]) if a}
 j=next(j for j in u if j>=0)
 u[j]-=sum(x for i,x in u.items() if i>=0)
 return u
def bound(q,rr,l,m,u):
 assert all(type(x)==int for x in u.values()) and (l or -1 not in u)
 z=dict(u);c=sum(map(abs,z.values()));assert c
 if -1 in z:
    g=z.pop(-1);z[8]=z.get(8,0)+g;z[7]=z.get(7,0)-g
 assert sum(z.values())==0
 def dot(k):return sum(v*rr[j][k] for j,v in z.items())
 t=dot(0)-abs(dot(1))*halfwidth(q['psi'])-abs(dot(2))*halfwidth(q['s'])
 return (min(r*t for r in q['clock'])-dot(4)-sum(abs(x)*(rr[j][3]+m*obs[j][3]) for j,x in z.items()))/c
def visit(q,idx,objectives,tar,tree=None,d=0):
 if tree is None:use=idx
 else:use=sorted({7,8}|{int(k) for i in objectives for k in tree['u'][str(i)] if int(k)>=0})
 assert set(use)<=set(idx)
 rr=rows(q,use)
 res={};pending=[];vec={}
 for i in objectives:
    u=lp(q,rr,*opts[i]) if tree is None else {int(k):x for k,x in tree['u'][str(i)].items()}
    a=bound(q,rr,*opts[i],u)
    vec[i]=u
    if (a<tar[i] and d<11) if tree is None else i in tree['pending']:pending.append(i)
    else:res[i]=a
 tr=dict(u=vec,pending=pending)
 if pending:
    k='psi' if d%2==0 else 's';mid=halfway(q[k]);tr['children']=[]
    for ix,I in enumerate([(q[k][0],mid),(mid,q[k][1])]):
        sub,vals=visit(dict(q,**{k:I}),idx,pending,tar,None if tree is None else tree['children'][ix],d+1)
        tr['children'].append(sub)
        for i in pending:res[i]=min(vals[i],res.get(i,vals[i]))
 return tr,res
def solve(drop,check=False):
 full=drop==9
 qs=readqs('aliases.json' if full else f'drop{drop}.json',full)
 ids=[i for i in range(159 if full else 9) if i!=drop or full]
 objs=range(6) if drop!=3 else [0]
 name=f'lower{drop}.json'
 old=json.loads((ROOT/name).read_bytes()) if check else None
 total={};trees=[]
 for j,q in enumerate(qs):
    t,v=visit(q,ids,objs,goals if full else targets,old['trees'][j] if old else None)
    trees.append(t)
    for i,r in v.items():total[i]=min(total.get(i,r),r)
    if full or min(v.values())<3960:print(j,q['cell'],len(json.dumps(t)),[float(v[i]) for i in objs],flush=True)
 result=dict(drop=drop,values=[total[i] for i in objs],trees=trees)
 print(drop,'minimum',[float(total[i]) for i in objs],flush=True)
 if check:assert json.loads(json.dumps(result,default=str))==old
 else:save(name,result)
if __name__=='__main__':
 geo=setup()
 for drop in map(int,sys.argv[1:]):solve(drop)
