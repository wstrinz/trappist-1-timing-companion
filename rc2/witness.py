from boot import *
import boxes as b
from chart_clock import *
from fractions import Fraction as F
from itertools import combinations
def setup_edge():
 b.geo=setup()
 d=b.geo[0];kin=d['kin']
 d['inside']=refine(kin,apparent(kin,d['star'],F(0),F(0),True),F(0))
def bracket(e,sg,psi,R,E,label,j):
 # edge-on member itself, either sign, arbitrary positive R
 i,n,y,w=b.obs[j];d=e.geo[0];ev=d['inside'][i];k=d['kin'][i]
 assert sg in [-1,1] and R>0 and type(label)==int
 p=e.line(dict(sign=sg,K=[0]*7),(i,label,y),psi,inside=True)
 u=p['u'];dt=up(a(abs(p['f0'])+p['error'])*e.tp/a(k['omega']*150),Q)+F('1e-12')
 assert 151*(abs(u)+dt)<18500
 def test(v):
    ell=sg*v//1
    return sg*e.guess(i,sg*v)-a(psi+label)+ball(((e.e/a(k['lo'])).asin()+a(abs(ell)*EPS))/e.tp)
 l,h=test(u-dt),test(u+dt)
 assert l< -a(ev['half_turns']) and h>a(ev['half_turns']) and max(abs(l),abs(h))*e.tp<a('.075')
 r=p['R']+ball(a(151*k['radial']*dt))
 pos=a(d['star']['position'])
 near=down(a(LAM).sqrt()*(r*a(1-ev['angular_window']**2/2)-pos)/e.T.z,Q)
 far=up(a(LAM).sqrt()*(r+pos)/e.T.z,Q)
 assert 0<near<far
 return lower(E+R*(u-dt-far)-y,10**9),ceil(E+R*(u+dt-near)-y,10**9)
def check(tr,ids,l,m):
 s,psi,R,E=map(F,tr['point'])
 assert -1<=s<=1 and len(ids)==len(tr['labels'])
 e=Surface((s,s),b.geo)
 residuals={}
 for j,n in zip(ids,tr['labels']):
    lo,hi=bracket(e,tr['sign'],psi,R,E,n,j)
    w=m*b.obs[j][3];shift=max(-w,min(w,(lo+hi)/2))
    residuals[j]=[lo-shift,hi-shift]
 if l:
    assert 7 in ids and 8 in ids
    residuals[-1]=[residuals[8][i]-residuals[7][1-i] for i in (0,1)]
 peak=max(abs(x) for r in residuals.values() for x in r)
 return dict(trial=tr,residuals=residuals,upper=peak)
def propose(q,ids,l,m,reps=4):
 for k in range(reps):
    rr=b.rows(q,ids)
    E,r,p,a1,t=b.lp(q,rr,l,m,True)
    R=halfway(q['clock'])+r
    def clean(v):return F(round(v*10**14),10**14)
    psi=clean(halfway(q['psi'])+p/R)
    s=clean(max(-1,min(1,halfway(q['s'])+a1/R)))
    q=dict(q,clock=(R-250,R+250),s=(max(-1,s-F('.025')),min(1,s+F('.025'))),psi=(psi-F('.005'),psi+F('.005')))
    if k==reps-2:q.update(s=(s-F('.000005'),s+F('.000005')) if abs(s)<F('.99999') else (s,s),psi=(psi-F('.000001'),psi+F('.000001')))
 e=Surface((s,s),b.geo)
 times=[(b.obs[i][2]-E)/R for i in ids]
 shift=round(-(min(times)+max(times))/2)
 labels=[b.bar(q,j)[1]+shift*b.aa.W[b.obs[j][0]] for j in ids]
 psi+=middle((e.gcenter[0]-24)*shift)
 return t,dict(point=[s,psi,R,E-R*shift],sign=q['sign'],labels=labels)
def choose(drop,ids,l,m,goal):
 if drop=='all':qs=[b.readqs('aliases.json',True)[2 if not l else 3]]
 else:qs=b.readqs('drop'+drop+'.json')
 cand=sorted([(b.lp(q,b.rows(q,ids),l,m,True)[-1],j) for j,q in enumerate(qs)])
 best=None
 for _,ix in cand[:10]:
    _,trial=propose(qs[ix],ids,l,m)
    try:r=check(trial,ids,l,m)
    except AssertionError as err:
        import traceback
        traceback.print_exc(limit=2)
        continue
    if not best or r['upper']<best['upper']:best=r
    if best['upper']<goal:break
 assert best
 print(drop,l,m,float(best['upper']),float(goal),flush=True)
 return best
def run(mode):
 setup_edge()
 out={}
 if mode=='all':
    goals=list(map(F,'4058.373905 4026.819019 3967.417215 4245.537306 4212.529010 4147.876034'.split()))
    for j,(l,m) in enumerate(b.opts):
        out[j]=choose('all',list(range(159)),l,m,goals[j])
        save('upper.json',out)
 else:
    for drop in ['5','01','03','13','3']:
        ids=[j for j in range(9) if str(j) not in drop]
        if drop=='3':
            for j in [3,4,5,2,1]:
                a=choose(drop,ids,*b.opts[j],b.targets[j])
                if a['upper']<b.targets[j]:out['3']=[j,a];break
        else:out[drop]=choose(drop,ids,0,0,b.targets[0])
        save('counter.json',out)
if __name__=='__main__':run(sys.argv[1])
