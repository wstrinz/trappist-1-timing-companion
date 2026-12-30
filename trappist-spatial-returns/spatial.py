"""Horizontal section of the exact nominal E36 spatial relative orbit."""
import hashlib
import json
import os
from pathlib import Path
import sys
from functools import lru_cache
from fractions import Fraction
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from flint import arb as A, arb_mat as M, ctx

if not __debug__:
    raise RuntimeError("Enable assertions for interval replay")
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent/"trappist-full-orbit"
OLD=HERE.parent/"trappist-mass-continuation"
ARCHIVE=Path(os.environ.get("TRAPPIST_ARCHIVE",Path.home()/"codex-scratch"))
def pinned(path,sha):
    data=path.read_bytes()
    if hashlib.sha256(data).hexdigest()!=sha:
        raise ValueError(f"Hash mismatch on {path}")
    return json.loads(data)
score=pinned(ROOT/"inputs/score36.json","c1886cedc4da3f83126de6625e39d161af68df5528ce0e3e29c18f4053aefce9")
assert score["all_72"] and score["reduced_contraction_pass"] and score["rho"]=="1e-12"
chart=pinned(OLD/"inputs/chart35-proposal.json",score["chart"])
seed=pinned(OLD/"inputs/center35-proposal.json",score["center"])
tight=pinned(ROOT/"tight-nominal-root.json","751dd4b3c7aed30dab1490fcb402c0d753f2aaae80dc9e46bf31cb12ebb8f337")
proof=pinned(ARCHIVE/"orbit-combined-replay-20261129/assembly.json","fa7c253107b54ed44b277ad69d1882e041ff5f4a08774c6e65eb898290b12cbe")
assert hashlib.sha256((OLD/"pilot31.py").read_bytes()).hexdigest()==score["source_sha256"]["pilot31.py"]
sys.path.insert(0,str(OLD))
from pilot31 import a,f
assert Path(sys.modules["pilot31"].__file__).resolve()==(OLD/"pilot31.py").resolve()
extra={0:"b82d7e786599274b21ebc0cba85fe721e1cd5d7fce5af4fd46cece7249eab225",
       1:"e9ff5d9f214cdee170526b36f36ecc1dcbe35b0f86326c6a0b492c339b7955d2",
       5:"e98f437fe487d31723f002bc9313bce1f1f3682853e26f58c4ffbbf1d4a352d9"}

def mat(rows,cols,func):
    return M([[func(i,j) for j in range(cols)] for i in range(rows)])

def eye(n):
    return mat(n,n,lambda i,j:int(i==j))

def transpose(B):
    return B.transpose()

def point(B):
    return np.array([[float(x.mid()) for x in row] for row in B.tolist()])

def mid(B):
    return M([[v.mid() for v in row] for row in B.tolist()])

def mag(B):
    return M([[v.abs_upper() for v in row] for row in B.tolist()])

def rowsum(B):
    return max(sum(v.abs_upper() for v in row).upper() for row in B.tolist())

def norm(B):
    """Spectral upper bound by a Gram row sum, optionally improved by squaring."""
    gram=transpose(B)*B if B.ncols()<=B.nrows() else B*transpose(B)
    return rowsum(gram).sqrt().upper()

def sharp(B):
    gram=transpose(B)*B if B.ncols()<=B.nrows() else B*transpose(B)
    # Square midpoints with an explicit perturbation bound to avoid wrapping.
    C=mid(gram)
    assert C==transpose(C)
    delta=gram-C
    err=max(rowsum(delta),rowsum(transpose(delta)))
    for _ in range(4):C=C*C
    return (rowsum(C).root(16)+err).sqrt().upper()

def invleft(B):
    return (transpose(B)*B).inv()*transpose(B)

def interval(pair):
    x,y=(A(tuple(v)) for v in pair)
    assert x<=y
    return x.union(y)

def nominal():
    assert chart["anchors"]==[0,1,5]
    eps=A(tight["radius"]).abs_upper()
    assert eps<a("2e-23")
    knots=[]
    for k,row in enumerate(tight["state"]):
        values=[]
        for j,q in enumerate(row):
            value=a(q)+A(0,eps)
            ref=a(seed["knots"][k][j])
            if k==0 and j in chart["anchors"]:value=ref
            else:assert abs(value-ref)<a(score["rho"])
            values.append(value)
        knots.append(values)
    period=a(tight["period"])+A(0,eps)
    assert abs(period-a(seed["time"]))<a(score["rho"]) and 150<period<151
    return knots,period

def omega(d):
    masses=list(map(a,chart["masses"]))
    def gram(i,j):
        if i%d!=j%d:return 0
        u,v=masses[i//d],masses[j//d]
        return (u if i==j else 0)-u*v/(1+sum(masses))
    n=d*7
    return mat(2*n,2*n,lambda i,j:gram(i,j-n) if i<n<=j else -gram(i-n,j) if j<n<=i else 0)

def generators(x):
    m=list(map(a,["1",*chart["masses"]]))
    b=[sum(m[i+1]*x[14+2*i+j] for i in range(7))/sum(m) for j in (0,1)]
    ff=f(x[:14]+[v-b[i%2] for i,v in enumerate(x[14:])],m,a(chart["lambda_reference"]))
    star=[-sum(m[i+1]*ff[14+2*i+j] for i in range(7)) for j in (0,1)]
    raw=ff[:14]+[v-star[i%2] for i,v in enumerate(ff[14:])]
    clockwise=[u for x0,y0 in zip(x[::2],x[1::2]) for u in (y0,-x0)]
    return M([[p,q] for p,q in zip(raw,clockwise)])

def tilts(x):
    return M([[y,-q] for q,y in zip(x[::2],x[1::2])])

def horizontal(x,planar):
    N=generators(x) if planar else tilts(x)
    O=omega(2 if planar else 1)
    G=transpose(N)*O
    if planar:
        # dH, -dJz. Flow and clockwise axial rotation annihilate both levels.
        assert all(v.contains(0) for v in (G*N).entries())
    else:
        assert (G*N)[0,1]>0
    L=transpose(invleft(transpose(G)))
    P=eye(N.nrows())-L*G
    if planar:P-=N*invleft(N)
    return P,G,L,N,O

def planar_panel(k):
    pins=dict(score["per_panel"][k]["cols"])
    if k==0:pins.update(extra)
    cols=[]
    for j in range(28):
        folder="orbit-e37-planar-jobq" if k==0 and j in extra else "orbit-e36-day-20261127"
        d=pinned(ARCHIVE/folder/"cols"/f"{k:02}-{j:02}.json",pins[j])
        assert (d["panel"],d["column"],d["radius"])==(k,j,score["rho"])
        assert all(d[key]==score[key] for key in ("chart","center","source_sha256"))
        cols.append(list(map(interval,d["derivative"])))
    return transpose(M(cols))

def normal_panel(k,knots):
    folder=ARCHIVE/("orbit-e39-vertical-pilot" if k==0 else "orbit-e40-vertical-hard-close" if k in (23,71) else "orbit-e41-vertical-sweep")
    rec=pinned(folder/f"matrix{k}.json",proof["pins"][str(k)])
    assert rec["panel"]==k
    keep=[i for i in range(14) if i not in (1,5)]
    cols=[]
    for j in keep:
        d=pinned(folder/(f"p{k}-{j}.json" if k else f"{j}.json"),rec["columns"][str(j)])
        assert int(d["seed"])==j and d["panel"]==k and d["radius"]==score["rho"]
        assert all(d["pins"][key]==score[key] for key in ("chart","center"))
        cols.append(list(map(interval,d["odd"])))
    N=tilts(knots[k])
    Y=tilts(knots[(k+1)%72])
    if k==71:
        u=a(chart["return_u"])
        c,s=(1-u*u)/(1+u*u),2*u/(1+u*u)
        Y=Y*M([[c,s],[-s,c]])
    B=transpose(M([eye(14).tolist()[i] for i in keep]+transpose(N).tolist()))
    return transpose(M(cols+transpose(Y).tolist()))*B.inv()

class Transport:
    """Sign-preserving midpoint transitions with operator errors from Duhamel."""
    def __init__(self,panels):
        self.centers=list(map(mid,panels))
        self.errors=[mag(t-b) for t,b in zip(panels,self.centers)]
        self.n=panels[0].nrows()
        self.prefix=[eye(self.n)]
        for b in self.centers:self.prefix.append(b*self.prefix[-1])
        self.inverses=[b.inv() for b in self.prefix]
        self.tails=[self.between(k,72) for k in range(73)]
        # The endpoint error is the signed propagation of the local errors.
        self.end=self.apply(eye(self.n))[-1]

    def between(self,i,j):
        return self.prefix[j]*self.inverses[i]

    def apply(self,B):
        bounds=[B]
        errors=[]
        for j,e in enumerate(self.errors,1):
            errors.append(e*mag(bounds[-1]))
            radius=M(self.n,B.ncols())
            for i,local in enumerate(errors,1):
                radius+=mag(self.between(i,j))*local
            bounds.append(self.prefix[j]*B+M([[A(0,v.upper()) for v in row] for row in radius.tolist()]))
        return bounds

@lru_cache(maxsize=1)
def build():
    ctx.prec=768
    knots,period=nominal()
    result=[]
    for planar in [True,False]:
        panels=[planar_panel(k) if planar else normal_panel(k,knots) for k in range(72)]
        region=horizontal(knots[0],planar)
        result.append((region,Transport(panels)))
    return result

def reduced():
    return tuple(P*T.end*P for (P,G,L,N,O),T in build())

if __name__=="__main__":
    for (P,G,L,N,O),T in build():
        D=P*T.end*P
        i=24 if T.n==28 else 12
        Q0=np.linalg.svd(point(P))[0][:,:i]
        E=M(Q0.tolist())
        K=transpose(E)*P*O*D*E
        Evals,V=np.linalg.eig(Q0.T@point(D)@Q0)
        print(T.n,"levels",float(sharp(L)),"generator inverse",float(sharp(invleft(N))),
              "linear uncertainty",float(norm(T.end-mid(T.end))),"metric eigenvalues",np.linalg.eigvalsh(point(K+transpose(K)))[[0,-1]],
              "relative widths",float(norm(K-mid(K))),"eigenbasis condition",np.linalg.cond(V),
              "eigenvalue moduli",np.min(abs(Evals)),np.max(abs(Evals)),flush=True)
