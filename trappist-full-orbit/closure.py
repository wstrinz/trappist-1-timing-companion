"""Border the E36 signed shooting preconditioner with fixed H,J and a variable rotation."""
import json,hashlib,subprocess,sys
from pathlib import Path
from fractions import Fraction as F
from flint import arb as A,arb_mat as M,arb_series as S,ctx
if not __debug__:raise RuntimeError("Replay requires Python assertions enabled")
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/"trappist-mass-continuation"
sys.path.insert(0,str(OLD))
from pilot31 import a,f
ctx.prec=896
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
chart=read(OLD/"inputs/chart35-proposal.json");seed=read(OLD/"inputs/center35-proposal.json")
score=read(ROOT/"inputs/score36.json");wit=read(ROOT/"inputs/witness34-floating.json")
assert sha(OLD/"pilot31.py")==score["source_sha256"]["pilot31.py"]
assert sha(ROOT/"inputs/witness34-floating.json")==score["witness"] and score["reduced_contraction_pass"]
assert sha(OLD/"inputs/chart35-proposal.json")==score["chart"] and sha(OLD/"inputs/center35-proposal.json")==score["center"]
X=[list(map(a,row)) for row in seed["knots"]];T=a(seed["time"]);u=a(chart["return_u"])
m=list(map(a,["1",*chart["masses"]]));lam=a(chart["lambda_reference"]);delta=a("1e-8")
assert m[3].overlaps(a("0.000013073")) and chart["anchors"]==[0,1,5]
free=chart["free"];rows=chart["rows"];omit=[15,17];phase=[1,5]
vec=lambda row:M([[v] for v in row])
cut=lambda G,ii,jj:M([[G[i,j] for j in jj] for i in ii])
Astep=[M([[a(q) for q in row] for row in bl]) for bl in wit["A"]]
timecol=[vec(list(map(a,q))) for q in wit["t"]]
def rot(x,c,s):
    return [v for p,q in zip(x[::2],x[1::2]) for v in (c*p+s*q,c*q-s*p)]
def nominal_rot(x):return rot(x,(1-u*u)/(1+u*u),2*u/(1+u*u))
def clockwise(x):return [v for p,q in zip(x[::2],x[1::2]) for v in (q,-p)]
def invariants(x,mass):
    zero=x[0]*0
    q=[[zero,zero]]+[x[k:k+2] for k in range(0,14,2)]
    drift=[sum(mass[j+1]*x[14+2*j+k] for j in range(7))/sum(mass) for k in range(2)]
    w=[[-t for t in drift]]+[[x[14+2*j+k]-drift[k] for k in range(2)] for j in range(7)]
    dot=lambda a,b:sum(p*q for p,q in zip(a,b))
    w2=[dot(v,v) for v in w];U=[zero]*8
    H=sum(mass[i]*w2[i]/2 for i in range(8));H1=-sum(mass[i]*w2[i]*w2[i]/8 for i in range(8))
    for i in range(8):
        for j in range(i):
            d=[p-q for p,q in zip(q[i],q[j])];ir=1/dot(d,d).sqrt()
            mm=mass[i]*mass[j]*ir
            H-=mm;U[i]+=mass[j]*ir;U[j]+=mass[i]*ir
            H1-=mm*(6*(w2[i]+w2[j])-14*dot(w[i],w[j])-2*dot(d,w[i])*dot(d,w[j])*ir*ir)/4
    H1+=sum(mass[i]*U[i]*U[i] for i in range(8))/2
    J=sum(mass[i]*(q[i][0]*w[i][1]-q[i][1]*w[i][0]) for i in range(8))
    return [H+lam*H1,J]
def gradients(x,mass=m):
    ctx.cap=2
    G=[]
    for j in range(29):
        xx=[S([t,int(i==j)]) for i,t in enumerate(x)]
        mm=[S([t,int(j==28 and i==3)]) for i,t in enumerate(mass)]
        G.append([v[1] for v in invariants(xx,mm)])
    return M(G).transpose()

class Border:
    # E36 inverse in its original 25 entrance coordinates and period;
    # eliminate a 2x2 Schur complement for entrance x_b and extra clockwise angle.
    def __init__(self):
        self.G=gradients(X[0]);self.H=M(28,28)
        for j,i in enumerate(free):self.H[i,j]=1
        self.H[0,26]=1
        D=[self.H]
        for k in range(72):
            z=Astep[k]*D[-1]
            for i in range(28):z[i,25]+=timecol[k][i,0]
            if k==71:
                for i,v in enumerate(clockwise(X[0])):z[i,27]+=v
            D.append(z)
        self.D=D
        C=cut(D[-1]-self.H,rows,range(28))
        self.E=cut(C,range(26),range(26)).inv()
        self.B=self.E*cut(C,range(26),[26,27])
        U=cut(self.G,[0,1],range(28))*self.H
        self.L=cut(U,[0,1],range(26));self.schur=cut(U,[0,1],[26,27])-self.L*self.B
        if self.schur.det().contains(0) or not self.schur.det().is_finite():
            print("unresolved border",self.schur.str(15),flush=True)
        self.S=self.schur.inv()
        self.geom=cut(self.G,[0,1],omit).det()
        assert not self.geom.contains(0) and not self.schur.det().contains(0)
    def solve(self,defects,levels):
        g=[M(28,1)]
        for k,r in enumerate(defects):g.append(Astep[k]*g[-1]+vec(r))
        v=-self.E*cut(g[-1],rows,[0])
        b=-self.S*(vec(levels)+self.L*v)
        p=vec((v-self.B*b).entries()+b.entries())
        return [(self.D[i]*p+g[i]).entries() for i in range(72)],p[25,0],p[27,0]

class Probe:
    def __init__(self,n,binary="probe",digits=25):
        self.digits=digits
        self.proc=subprocess.Popen([str(ROOT/binary),str(n)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    def __call__(self,k,x,mass,period,d,dm=0,dt=0):
        values=[period/72,A(dt)/72]
        for j,v in enumerate(mass):values += [v,A(dm if j==3 else 0)]
        for p,q in zip(x,d):values += [p,q]
        self.proc.stdin.write(" ".join(v.mid().str(self.digits,radius=False) for v in values)+"\n");self.proc.stdin.flush()
        v=list(map(A,self.proc.stdout.readline().split()));assert len(v)==56
        yy,dd=v[::2],v[1::2]
        return (nominal_rot(yy),nominal_rot(dd)) if k==71 else (yy,dd)
    def close(self):
        self.proc.stdin.close();assert self.proc.wait()==0
def vmax(z):return max(v.abs_upper() for row in z for v in row)
def number(v):return v.mid().str(36,radius=False)
def run():
    M0=Border();probe=Probe(6);zero=[A(0)]*28
    forcing=[probe(k,x,m,T,zero,dm=1)[1] for k,x in enumerate(X)]
    d,dt,da=M0.solve(forcing,[M0.G[i,28] for i in range(2)])
    # Defect-correct the predictor against the numerical flow instead of relying
    # on equality of surrogate derivatives with the true Jacobian.
    for j in range(4):
        d=[[p.mid() for p in row] for row in d];dt=dt.mid();da=da.mid()
        defects=[]
        for k,x in enumerate(X):
            yy,t=probe(k,x,m,T,d[k],dm=1,dt=dt)
            if k==71:t=[a+da*b for a,b in zip(t,clockwise(yy))]
            defects.append([p-q for p,q in zip(t,d[(k+1)%72])])
        lev=[(M0.G*vec(d[0]+[A(1)]))[i,0] for i in range(2)]
        dd,dtt,daa=M0.solve(defects,lev)
        print("slope iteration",j,float(vmax(defects)),float(vmax(dd)),flush=True)
        d=[[p+q for p,q in zip(v,w)] for v,w in zip(d,dd)];dt+=dtt;da+=daa
        if vmax(dd)<a("1e-7"):break
    d=[[p.mid() for p in row] for row in d];dt=dt.mid();da=da.mid()
    out=dict(period_slope=number(dt),angle_slope=number(da),knot_slope=[[number(q) for q in r] for r in d],
             border_det=str(M0.schur.det()),omitted_det=str(M0.geom),observations=[])
    for par in (-delta,A(0),delta):
        mm=m[:];mm[3]+=par
        xx=[[p+par*q for p,q in zip(v,w)] for v,w in zip(X,d)]
        defects=[]
        for k,x in enumerate(xx):
            y,_=probe(k,x,mm,T+par*dt,zero)
            if k==71:y=rot(y,(par*da).cos(),(par*da).sin())
            defects.append([p-q for p,q in zip(y,xx[(k+1)%72])])
        levels=[p-q for p,q in zip(invariants(xx[0],mm),invariants(X[0],m))]
        dx,dT,dA=M0.solve(defects,levels)
        out["observations"].append(dict(mu=number(par),closing=list(map(number,defects[-1])),levels=list(map(number,levels)),
                    preconditioned_max=number(max(vmax(dx),abs(dT),abs(dA))),period_correction=number(dT),angle_correction=number(dA)))
    assert all(A(z["preconditioned_max"]).is_finite() for z in out["observations"])
    probe.close()
    (ROOT/"predictor.json").write_text(json.dumps(out,indent=1))
    print("slope scales",float(vmax(d)),float(dt),float(da),"preconditioned trials",[s["preconditioned_max"] for s in out["observations"]],flush=True)
if __name__=="__main__":run()
