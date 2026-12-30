from boot import *
import free_scale as fs
from fractions import Fraction as F
from itertools import product
from collections import Counter
W=[24,15,9,6,4,3,2]
P='bcdefgh'
keys='b78 c70 d33 e182 f58 g0 h59 b1964 h140'.split()
def read(f):return json.loads((O/f).read_bytes())
def data():
 d=read('results/global.json');d['event']=read('results/wide.json')['event']
 obs=read('inputs/spitzer.json')['observations']+read('inputs/legacy-jwst.json')['agol']
 m={p+str(k):(P.index(p),k,(F(t)-8000)*86400,F(w)*86400) for p,k,t,w in obs}
 assert len(m)==180
 return d,[m[k] for k in keys]
def ceil(x):return -(-x//1)
def ir(lo,hi):return range(ceil(lo),hi//1+1)
def intersect(a,b):return max(a[0],b[0]),min(a[1],b[1])
def windows(d,obs,B=4400):
 g=[fs.gain(d,i) for i in range(7)]
 assert max(F(e['delay_model']) for e in d['event'])<F('.0016')
 D=obs[7][2]-obs[0][2];L=obs[8][2]-obs[6][2]
 m=F(150)*(D-2*B)/F('37000.0032')
 a=fs.alpha(d,0);h=fs.alpha(d,6)
 assert 0<a<1 and 0<h<1 and L>2*B
 for x in range(1,((D+2*B)*g[0][1]/m+a)//1+1):
    r=(max(m,(D-2*B)*g[0][0]/(x+a)),(D+2*B)*g[0][1]/(x-a))
    for y in ir((L-2*B)*g[6][0]/r[1]-h,(L+2*B)*g[6][1]/r[0]+h):
        assert y>0
        t=intersect(r,((L-2*B)*g[6][0]/(y+h),(L+2*B)*g[6][1]/(y-h)))
        if t[0]<=t[1]:yield x,y,t
def solve(d,obs,B=4400):
 cand=list(windows(d,obs,B));print('global pairs',len(cand),[(x,y) for x,y,t in cand][:10],flush=True)
 # For each mass cell fix the time origin at the observed first b date.
 # Clock units seconds/return. K for each first sighting uses printed label only as an offset.
 out=[];counts=Counter()
 for j,cell in enumerate(d['cells']):
    G=[tuple(map(F,q['gain'])) for q in cell]
    half=[];az=[];lag=[]
    for i,q in enumerate(cell):
        lo,hi=map(F,q['az']);u,v=map(F,q['residual']);e=d['event'][i]
        assert F(e['front'])>F(d['star']['position'])+F(e['sky_error'])
        t=G[i][1]*F(e['delay_model'])/300
        half.append((hi-lo+v-u)/2+F(e['half_turns'])+t)
        az.append((lo+hi+u+v)/2);lag.append(t)
        assert 0<half[-1]<F('.5') and G[i][0]>0
        assert G[i][0]-W[i]==G[0][0]-24 and G[i][1]-W[i]==G[0][1]-24
    for x,y,r in cand:
        for i,k,idx in [(0,x,7),(6,y,8)]:
            Δ=obs[idx][2]-obs[i][2]
            r=intersect(r,((Δ-2*B)*G[i][0]/(k+2*half[i]),(Δ+2*B)*G[i][1]/(k-2*half[i])))
        if r[0]>r[1]:continue
        counts[x,y]+=1
        for sign in (-1,1):
            ab=[]
            for ii,(i,n,t,w) in enumerate(obs):
                n=obs[0][1]+x if ii==7 else obs[6][1]+y if ii==8 else n
                dt=t-obs[0][2]
                assert dt>=0
                u=sign*az[i]+lag[i]-n
                rad=half[i]+G[i][1]*B/r[0]
                ab.append((u+G[i][0]*dt/r[1]-rad,u+G[i][1]*dt/r[0]+rad))
            for i in [0,6]:ab[i]=intersect(ab[i],ab[7 if i==0 else 8])
            if any(l>u for l,u in ab):continue
            for kc in range(9):
                # Gi*phi - psi lies in K_i - ab_i
                ranges=[]
                for i in range(2,7):
                    f=F(W[i]-W[1],9);h=1-f
                    ranges.append(ir(ab[i][0]-f*ab[0][0]+h*(kc-ab[1][1]),ab[i][1]-f*ab[0][1]+h*(kc-ab[1][0])))
                for tail in product(*ranges):
                    K=(0,kc,*tail)
                    z=[(k-hi,k-lo) for k,(lo,hi) in zip(K,ab)]
                    φ=(-10**8,10**8)
                    for i,(lo,hi) in enumerate(z):
                        for l in range(i):
                            φ=intersect(φ,((z[l][0]-hi)/(W[l]-W[i]),(z[l][1]-lo)/(W[l]-W[i])))
                    if φ[0]>φ[1]:continue
                    psi=(-10**9,10**9)
                    for i,(lo,hi) in enumerate(z):
                        val=[t*u for t in G[i] for u in φ]
                        psi=intersect(psi,(min(val)-hi,max(val)-lo))
                    if psi[0]<=psi[1]:
                        out.append(dict(cell=j,sign=sign,K=K,clock=r,psi=psi,s=(F(j-32,32),F(j-31,32)),x=x,y=y))
 print('survivors',len(out),Counter((v['x'],v['y'],v['sign'],v['K']) for v in out).most_common(8),flush=True)
 return out
if __name__=='__main__':
 a=solve(*data());save('aliases.json',a)

