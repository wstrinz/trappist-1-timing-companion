"""Keep shared-mass Taylor coefficients when validating a complex panel domain."""
from complex_domain import *
from flint import acb_series as CS
from math import comb
import os

def bound_at(coeff,j):
    return coeff[j]+rectangle(sum((comb(i,j)*abs(v).upper() for i,v in enumerate(coeff) if i>j),A(0)))

def run(k,b,outer,eps,d,chunks,steps,real_parameter=False,dilation=1,planar_only=False):
    ctx.prec=224;ctx.cap=d+1
    assert 2<=d<=14 and chunks>0 and steps>=2
    b0=F(b);R=F(outer);eta=F(eps);assert -1<=b0<=1 and R>0 and eta>=0
    ctrl=read(ROOT/"complex-controls.json");assert ctrl["engine"]==sha(ROOT/"complex-flow") and ctrl["builder"]==sha(ROOT/"build_complex.py")
    path=ROOT/"family-polynomial.json";poly=[list(map(a,row)) for row in read(path)["coefficients"]]
    for j in phase:poly[0][j]=X[0][j];assert all(row[j].is_zero() for row in poly[1:])
    def coeff(j):return [C(v) for v in translate([row[j] for row in poly],a(b0),a(R),len(poly)-1)]
    def range_at(p,j):
        if not real_parameter:return bound_at(p,j)
        # Real normalized offset in [-1,1]. Rectangular complex shooting
        # perturbations are still admitted independently in the constant term.
        z=C(0);unit=C(A(0,1))
        for i in reversed(range(j,len(p))):z=z*unit+comb(i,j)*p[i]
        return z
    def convert(p,unknown=False):
        p=p+[C(0)]*max(0,d+1-len(p))
        z=p[:d]+[range_at(p,d)]
        if unknown:z[0]+=rectangle(a(eta))
        return z
    if planar_only:assert real_parameter and eta>0
    dim=3 if eta and not planar_only else 2;zero=[C(0)]*(d+1)
    xx=[coeff(k*28+j) for j in range(28)]
    x=[convert(v,True) for i in range(0,28,2) for v in xx[i:i+2]+([zero] if dim==3 else [])]
    t=[z/chunks for z in convert(coeff(-2),True)]
    mass=[C(m[3]+delta*a(b0)),C(delta*a(R))]+[C(0)]*(d-1)
    graph=ROOT/f"adm-{dim}.graph"
    def regional(row):return [range_at(row,j) for j in range(d)]+[row[d]]
    assert dilation in (1,2,4,8,16,32)
    def advance(rows):
        if dilation==1:return solve_jet(graph,rows,8,steps)
        # Reparameterization of the truncated algebra: every product has
        # homogeneous total degree. Dyadic scaling adjusts Picard padding
        # for high coefficients without changing the physical mass range.
        scaled=[[v*dilation**j for j,v in enumerate(row)] for row in rows]
        return [[v/dilation**j for j,v in enumerate(row)] for row in solve_jet(graph,scaled,8,steps)]
    for piece in range(chunks):
        try:
            at_center=advance([row[:d] for row in x+[mass,t]])
            global_jet=advance([regional(row) for row in x+[mass,t]])
        except ArithmeticError as exc:
            raise ArithmeticError(f"mass jet failed on time chunk {piece+1}/{chunks}: {exc}") from exc
        x=[c+[g[d]] for c,g in zip(at_center,global_jet)]
    if k==71:
        ang=convert(coeff(-1),True)
        ca=CS(ang[:d]+[C(0)]);full=CS(regional(ang))
        for i in range(0,len(x),dim):
            pair=x[i:i+2];c=rot(nominal_rot([CS(v[:d]+[C(0)]) for v in pair]),ca.cos(),ca.sin())
            g=rot(nominal_rot([CS(regional(v)) for v in pair]),full.cos(),full.sin())
            x[i:i+2]=[[v[j] for j in range(d)]+[w[d]] for v,w in zip(c,g)]
    dst=[coeff(28*((k+1)%72)+j) for j in range(28)]
    dest=[convert(v) for i in range(0,28,2) for v in dst[i:i+2]+([zero] if dim==3 else [])]
    bounds=[sum(abs(z-w).upper() for z,w in zip(row,other)).upper() for row,other in zip(x,dest)]
    ans=max(bounds);assert ans.is_finite()
    out=dict(panel=k,center=str(b0),outer=str(R),unknown_perturbation=str(eta),spatial_dimension=dim,
             degree=d,chunks=chunks,steps=steps,polynomial=sha(path),graph=sha(graph),
             controls=sha(ROOT/"complex-controls.json"),residual_bound=box(ans),row_bounds=list(map(box,bounds)),
             scope="Seam rows only on the entire complex disk; fixed invariant levels are checked separately.")
    if eta:out["jacobian_bound"]=box((ans/a(eta)).upper())
    if real_parameter:
        last=[abs(row[d]-other[d]).upper() for row,other in zip(x,dest)]
        out.update(scope="Real mass cell and independent complex shooting perturbations",
                   highest_residual_coefficient=list(map(box,last)),
                   normalized_derivative_over_factorial=box((max(last)/a(R)**d).upper()))
        if eta:
            out["normalized_jacobian_derivative_over_factorial"]=box((max(last)/(a(R)**d*(a(eta)-a("1e-15")))).upper())
    folder=ROOT/("real-jet-bounds" if real_parameter else "complex-domains");folder.mkdir(exist_ok=True)
    tag="-".join(str(v).replace("/","_") for v in (k,b0,R,eta,d,chunks,steps))
    if dilation!=1:
        tag+=f"-scale-{dilation}";out["jet_dilation"]=dilation
    if planar_only:tag+="-planar"
    dst=folder/f"centered-{tag}.json";tmp=dst.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(out,indent=1));tmp.replace(dst)
    print("centered analytic disk",k,R,"residual cap",float(ans),flush=True)
    return dst
if __name__=="__main__":
    dilation=next((int(v.split("=")[1]) for v in sys.argv[8:] if v.startswith("--scale=")),1)
    run(int(sys.argv[1]),*sys.argv[2:5],*map(int,sys.argv[5:8]),real_parameter="--real" in sys.argv[8:],
        dilation=dilation,planar_only="--planar" in sys.argv[8:])
