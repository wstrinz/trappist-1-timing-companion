"""Interval congruence for the invariant metric, with Euclidean section charts."""
from flint import acb as C, acb_mat as CM
from spatial import (A,M,ctx,np,ARCHIVE,proof,nominal,horizontal,
    transpose,invleft,norm,sharp,point,mat,eye,interval,pinned,a,mag)
from fractions import Fraction

SCALE=10**11

def complex_pair(pair):
    return C(*(a(Fraction.from_float(float.fromhex(v))) for v in pair))

def mass_metric(planar):
    """K = SCALE*sym(Omega A), in orthogonally projected coordinates.
    S maps a real unit ball into the ambient tangent; W is its inverse on the chart.
    """
    ctx.prec=224
    base=ARCHIVE/"orbit-combined-replay-20261129"
    x=nominal()[0][0]
    P,G,L,N,O=horizontal(x,planar)
    if planar:
        # E38 uses zero phase rows 1,5, solves levels in rows 15,17.
        record=pinned(base/"quotient-chart.json","ea1fcbfca1a6ad0238bd7742b022ad0e1e7e2c5062af1e5cb34201743cfadca2")
        free=record["physical_free"]
        assert sorted(free)==[j for j in range(28) if j not in (1,5,15,17)]
        Z=mat(28,24,lambda i,j:int(i==free[j]))
        Y=mat(28,2,lambda i,j:int(i==(15,17)[j]))
        K=Z-Y*(G*Y).inv()*G*Z
        assert all(v.overlaps(interval(t)) for row,ref in zip(K.tolist(),record["basis"],strict=True)
                   for v,t in zip(row,ref,strict=True))
        spec=pinned(base/"spectrum.json","c967aba257ae75c9bf2ac961c19bb0b2debf0e7149b552b27cfaffe1bae2e5c3")
        V=CM([[complex_pair(z) for z in row] for row in spec["proposal"]["v"]])
        D=[complex_pair(z) for z in spec["proposal"]["c"]]
        R=M([[interval(z).abs_upper() for z in row] for row in spec["abs_defect"]])
        # E38: V^-1 A V = diag(D)+E, |E| <= R, in the archived pivot chart.
        H=V.transpose().conjugate()*CM(transpose(K)*O*K)*V
        residual=M([[abs(v).upper() for v in row] for row in H.tolist()])*R
        diagonal=[(H[i,i]*D[i]).real.mid() for i in range(24)]
        assert min(diagonal)>0
        def defect(i,j):
            v=H[i,j]*(D[j]-D[i].conjugate())/2
            if i==j:v-=diagonal[i]
            return (abs(v)+(residual[i,j]+residual[j,i])/2)/(diagonal[i]*diagonal[j]).sqrt()
        err=max(sum(defect(i,j) for j in range(24)).upper() for i in range(24))
        assert all(V[i,j].conjugate()==V[i,j+1] for i in range(24) for j in range(0,24,2))
        assert all(diagonal[j]==diagonal[j+1] for j in range(0,24,2))
        def real_basis(i,j):
            v=V[i,j-j%2]
            return (v.real if j%2==0 else v.imag)*(2/(diagonal[j]*SCALE)).sqrt()
        S=P*K*mat(24,24,real_basis)
    else:
        free=[j for j in range(14) if j not in (1,5)]
        Z=mat(14,12,lambda i,j:int(i==free[j]))
        K=Z-N*(G*N).inv()*G*Z
        U=transpose(K)*O*K
        assert all(v.overlaps(interval(z)) for v,z in zip(U.entries(),proof["omega"],strict=True))
        Q=M(12,12,[interval(v) for v in proof["methods"]["telescoped"]["matrix"]])
        H=U*Q*SCALE
        Y=(H+transpose(H))/2
        ref=M(np.linalg.inv(np.linalg.cholesky(point(Y)).T).tolist())
        err=norm(transpose(ref)*Y*ref-eye(12))
        S=K*ref
    assert err<1
    W=invleft(S)*P
    assert all(v.contains(0) for v in (W*S-eye(len(free))).entries())
    assert all(v.contains(0) for v in (S*W-P).entries())
    return S,W,err,P,G,L,N,O

if __name__=="__main__":
    for planar in (True,False):
        S,W,err,P,G,L,N,O=mass_metric(planar)
        print("planar" if planar else "normal","defect",float(err),"embed",float(sharp(S)),
              "extract",float(sharp(W)),"left",float(sharp(L)))
