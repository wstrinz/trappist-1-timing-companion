from fractions import Fraction as F
from flint import arb,acb,arb_mat,acb_mat,ctx
from pilot31 import a
def ident(n):return arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
def get(A):return [[A[i,j] for j in range(A.ncols())] for i in range(A.nrows())]
def mid(A):return arb_mat([[a.mid() for a in r] for r in get(A)])
def absU(A):return arb_mat([[abs(a).upper() for a in r] for r in get(A)])
def toacb(A):return acb_mat(get(A))
class Pieces:
 def __init__(self,A):
  self.A=A;self.n=n=A[0].nrows();self.L=L=len(A);self.B=B=list(map(mid,A));self.E=E=[a-b for a,b in zip(A,B)];self.D=D=list(map(absU,E))
  ctx.prec=2450
  P=[ident(n)]
  for b in B:P.append(b*P[-1])
  ctx.prec=192
  self.P=P;self.Pi=I=[p.inv() for p in P];self.absP=AP=list(map(absU,P))
  self.loss=[arb_mat(n,n)]
  for j in range(1,L+1):
   z=arb_mat(n,n)
   for i in range(j):
    X=absU(P[j]*I[i+1])
    z+=X*(D[i]*(AP[i]+self.loss[i]))
   self.loss.append(absU(z))
  self.end=[P[L]*I[i+1] for i in range(L)]
 def delta(self,H,K=None):
  # First-order model plus an entrywise enclosure of all terms with
  # at least two local perturbations. H can already contain z-dependent
  # preconditioning and rotation, avoiding subsequent dependency loss.
  cm=isinstance(H,acb_mat);n=H.nrows()
  K=(toacb(ident(self.n)) if cm else ident(self.n)) if K is None else K
  m=K.ncols();KA=absU(K)
  tot=(acb_mat if cm else arb_mat)(n,m);err=arb_mat(n,m)
  for i,C in enumerate(self.end):
   h=H*(toacb(C) if cm else C)
   F=toacb(self.E[i]) if cm else self.E[i]
   p=toacb(self.P[i]) if cm else self.P[i]
   tot+=h*F*(p*K)
   err+=absU(h)*(self.D[i]*(self.loss[i]*KA))
  r=get(err)
  for i in range(n):
   for j in range(m):
    a=arb(0,r[i][j].upper())
    tot[i,j]+=acb(a,a) if cm else a
  return tot
 def enclosure(self):
  return self.P[-1]+self.delta(ident(self.n))
def require(x,why):
    if not x:raise ValueError(why)
def raw(z):return [float(z.real).hex(),float(z.imag).hex()]
def point(r):return acb(*(a(F(float.fromhex(u))) for u in r))
def mk(A):
    import numpy as np
    m=A.nrows();ev,V=np.linalg.eig(np.array([[float(A[i,j].mid()) for j in range(m)] for i in range(m)]))
    return dict(c=[raw(z) for z in ev],v=[[raw(z) for z in row] for row in V])
def diag(c):
    return acb_mat([[v if i==j else 0 for j in range(len(c))] for i,v in enumerate(c)])
def cert(A,props,Boverride=None):
    n=A.nrows();c=list(map(point,props["c"]));V=acb_mat([[point(z) for z in r] for r in props["v"]])
    require(V.nrows()==V.ncols()==len(c)==n,"basis shape")
    AA=acb_mat([[A[i,j] for j in range(n)] for i in range(n)])
    B=V.inv()*(AA*V-V*diag(c)) if Boverride is None else Boverride;U=arb_mat([[abs(B[i,j]).upper() for j in range(n)] for i in range(n)])
    sep=[min(abs(x-y).lower() for j,y in enumerate(c) if j!=i) for i,x in enumerate(c)]
    require(all(s>0 for s in sep),"distinct centers")
    G=arb_mat([[4*U[i,j]/sep[i] for j in range(n)] for i in range(n)])
    w=arb_mat([[1] for i in range(n)])
    for it in range(20):
        nx=G*w
        if all(nx[i,0]<w[i,0] for i in range(n)):break
        big=max(x.upper() for x in nx.entries())
        if not big>0:break
        w=arb_mat([[(nx[i,0]/big+arb(2)**-40).upper()] for i in range(n)])
    b=U*w;r=[(b[i,0]/w[i,0]).upper() for i in range(n)]
    require(all(z>0 for z in w.entries()),"nonpositive weights")
    unique=[all(abs(c[i]-c[j]).lower()>r[i]+r[j] for j in range(n) if i!=j) for i in range(n)]
    reflected=[]
    for i in range(n):
        m=abs(c[i]).lower()
        if not m>r[i]:reflected.append(False);continue
        new=1/c[i].conjugate();rr=(r[i]/(m*(m-r[i]))).upper()
        reflected.append(all(abs(new-c[j]).lower()>rr+r[j] for j in range(n) if i!=j))
    return dict(dimension=n,singletons=sum(unique),unit_roots=sum(x and y for x,y in zip(unique,reflected)),nonreal_unit_roots=sum(x and y and abs(t.imag).lower()>b for x,y,t,b in zip(unique,reflected,c,r)),max_radius=str(max(r)),max_fraction_of_separation=str(max(x/y for x,y in zip(r,sep))),radius=[str(x) for x in r])
