"""A Kepler rotation identity for the real quadratic Taylor coefficient at E36."""
from fractions import Fraction as F
from spatial import (A,M,a,ctx,nominal,mat,transpose,sharp,eye,HERE,pinned,
                     generators,omega)
from metric import mass_metric,SCALE
from transport import rounded
from body import primary_data, size, ROTATION_SHA, I
import field

def level_curvature(raw,d):
    """Hessian of the level map restricted to the metric unit ball at zero."""
    x=nominal()[0][0]
    components=[]
    for planar in (True,False):
        S,W,err,P,G,L,N,O=mass_metric(planar)
        U=S/(1-err).sqrt()
        dim=2 if planar else 1
        n=7*dim
        def jac(i,j):
            if i<n:return int(j==i+n)
            if j>=n or (i-n)//dim!=j//dim:return 0
            k=j//dim
            q=x[2*k:2*k+2] if planar else [A(0)]
            r2=sum(y*y for y in x[2*k:2*k+2])
            return (3*q[i%dim]*q[j%dim]/r2-int(i-n==j))/(r2*r2.sqrt())
        primary=mat(2*n,2*n,jac)
        components.append((U,O,L,sharp(transpose(U)*O*primary*U),sharp(transpose(U)*O*L)))
    # Energy Hessian from the primary field plus the perturbing Jacobian.
    m=list(map(a,raw["masses"]))
    sep=[list(map(a,row)) for row in raw["pair"]]
    r=list(map(a,raw["star"]))
    def coupling(i,j):
        result=2*m[j]/r[j]**3
        if i!=j:return result+2*m[j]/sep[i][j]**3
        return result+sum(2*m[l]/sep[i][l]**3 for l in I if l!=i)
    error=sharp(mat(7,7,coupling))+a(raw["pn1"])
    h=max(c[3] for c in components)+max(m)*error*a(d["embed"])**2
    U,O,*_=components[0]
    rot=mat(28,28,lambda i,j:(1 if i%2==0 else -1)*int(j==(i^1)))
    axial=sharp(transpose(U)*O*rot*U)
    # Transverse Hessian has zero diagonal blocks. Bilinear estimate from
    # 2 |z_p| |z_v| <= |z|^2, with the combined input norm at most one.
    transverse=max(m)*sharp(U)*sharp(components[1][0])
    level=size([h,axial,transverse])
    slope=2*SCALE*max(c[4] for c in components)*level
    return level,slope

def compare(d,records=None):
    raw=field.certify(d["field"]["pad"])
    level,slope=level_curvature(raw,d)
    ctx.prec=144
    motions=pinned(HERE/"rotations.json",ROTATION_SHA)
    m,r,R,sep,length,extra,H,tail=primary_data(d)
    step=nominal()[1].upper()/144
    logs=[(1+2/x**3)/2 for x in r]
    E=[(step*L).exp().upper() for L in logs]
    J=[((v-1)/L).upper() for v,L in zip(E,logs)]
    HT=list(map(list,zip(*H)))
    def envelope(c,rem,coupling):
        v=rem
        for _ in range(20):
            force=[c[i]*extra[i]+sum(coupling[i][j]*(length[j]*c[j]+v[j]) for j in I) for i in I]
            trial=[(E[i]*rem[i]+J[i]*force[i]).upper() for i in I]
            if all(trial[i]<v[i] for i in I):return v
            v=[(x*a("1.000001")+a("1e-20")).upper() for x in trial]
        raise ValueError("rotation residual inclusion")
    boundary,bulk,jumps=A(0),A(0),A(0)
    previous=None
    for j in range(73):
        p=[list(map(a,row)) for row in motions["planar"][j]]
        n=[list(map(a,row)) for row in motions["normal"][j]]
        alpha,gamma=[t[0] for t in p],[t[2] for t in p]
        du,dv=([max(b[k],e[k]) for b,e in zip(p,n)] for k in (1,3))
        u=envelope(alpha,du,H)
        v=envelope(gamma,dv,HT)
        X=[length[i]*alpha[i]+u[i] for i in I]
        Y=[length[i]*gamma[i]+v[i] for i in I]
        pos=[R[i]*alpha[i]+u[i] for i in I]
        vel=[R[i]*gamma[i]+v[i] for i in I]
        if j==0 or j==72:
            boundary+=sum((gamma[i]*length[i]+dv[i])*
                          (alpha[i]**2*length[i]/2+alpha[i]*du[i]) for i in I)
        face=A(0)
        if previous is not None:
            # The jump of the rotation primitive at a shared half-panel
            # face is (a-b) J ((ell-aJx)+(ell-bJx))/2.
            jumps+=sum(Y[i]*(previous[i]+u[i])**2/(2*r[i]) for i in I)
            face=size([(previous[i]+u[i])**2/(2*r[i]) for i in I])
        previous=u
        integral=A(0)
        residual=[]
        mixed=[]
        for i in I:
            central=3*u[i]**2/r[i]**4
            mutual=sum(3*m[k]*(pos[i]+pos[k])**2/sep[i][k]**4 for k in I if i!=k)
            recoil=sum(3*m[k]*pos[k]**2/r[k]**4 for k in I)
            commutator=alpha[i]**2*extra[i]/2+sum(H[i][k]*(
                (alpha[i]+alpha[k])*X[k]+alpha[k]**2*length[k]/2) for k in I)
            integral+=vel[i]*(central+mutual+recoil)+Y[i]*commutator
            residual.append(central+mutual+recoil+commutator)
            # One argument follows the actual linear solution, the other
            # has arbitrary unit Euclidean norm.
            mixed.append(6*(pos[i]/r[i]**4+sum(m[k]*pos[k]/r[k]**4 for k in I)
                +sum(m[k]*A(2).sqrt()*(pos[i]+pos[k])/sep[i][k]**4 for k in I if k!=i)))
        integral+=size(Y)*a(raw["pn2"])*size(X)**2/2
        bulk+=integral*step*(1 if j in (0,72) else 2)
        if records is not None:
            row=dict(face=face,primitive=size([alpha[i]**2*length[i]/2+alpha[i]*u[i] for i in I]),
                     linear=size(X),dual=size(Y),mixed=size(mixed)+2*a(raw["pn2"])*size(X),
                     raw=size(residual)+a(raw["pn2"])*size(X)**2/2,projected=integral)
            records.append({k:F(rounded(v)) for k,v in row.items()})
    initial=a(d["suffix"][0])*a(d["level"])*level/2
    z=a(d["prefix"][-1])
    w=a(d["event_linear"])
    # At zero signed correction the pure endpoint Hessian is zero.
    event=a(d["extract"])*((a(raw["first"])**2+1).sqrt()*z*w+a(raw["event2"])*w*w/2)
    return {k:F(rounded(v)) for k,v in dict(bulk=bulk,jumps=jumps,boundary=boundary,
        initial=initial,event=event,level2=level,form_derivative=slope,
        beta2=bulk+jumps+boundary+initial+event).items()}

if __name__=="__main__":
    from bounds import transport_inputs
    print({k:float(v) for k,v in compare(transport_inputs()).items()})
