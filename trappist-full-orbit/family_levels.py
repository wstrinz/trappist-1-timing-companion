"""Check both phase gauges, invariant residuals and the omitted minor on the full mass axis."""
from spectral_seam import *

def run():
    ctx.prec=384
    path=ROOT/"family-polynomial.json";p=read(path);coef=[list(map(a,row[:28])) for row in p["coefficients"]]
    for j in phase:
        assert all(row[j].is_zero() for row in coef[1:])
        assert p["exact_phase"][str(j)]==seed["knots"][0][j]
        coef[0][j]=X[0][j]
    target=read(ROOT/"tight-nominal-root.json");levels=list(map(A,target["level_intervals"]))
    center=[v.mid() for v in levels]
    def point(s):
        x=coef[-1]
        for row in reversed(coef[:-1]):x=[z+s*w for z,w in zip(row,x)]
        return x
    # Enclose one branch of every pair potential on the complex disk.
    outer=F(2);x=[C(c[0])+rectangle(sum(v.abs_upper()*a(outer)**j for j,v in enumerate(c[1:],1))) for c in zip(*coef)]
    pos=[[C(0),C(0)]]+[x[i:i+2] for i in range(0,14,2)]
    for i,y in enumerate(pos):
        for z in pos[:i]:
            rr=sum((u-v)**2 for u,v in zip(y,z));assert rr.real>0 or not rr.imag.contains(0)
    mm=list(map(C,m));mm[3]+=delta*rectangle(a(outer))
    assert not sum(mm).contains(0)
    whole=[abs(v-w).upper() for v,w in zip(invariants(x,mm),levels)]
    nodes,W,factor=weights(49,outer)
    vals=[]
    for z in nodes:
        mm=m[:];mm[3]+=a(z)*delta
        vals.append([v-w for v,w in zip(invariants(point(a(z)),mm),center)])
    series=W*M(vals)
    tail=[(a(factor)*v+w.rad()).upper() for v,w in zip(whole,levels)]
    cap=[(sum(series[j,i].abs_upper() for j in range(49))+tail[i]).upper() for i in range(2)]
    # This width around the entrance is a separate geometric allowance. Any
    # subsequent shooting proof must enclose the whole closing segment here.
    allowance=a("1e-7");hulls=[];transverse=[]
    for i in range(32):
        mid=F(2*i+1,32)-1;s=a(mid)+A(0,a("1/32").upper());mm=m[:];mm[3]+=delta*s
        xx=[v+A(0,allowance.upper()) for v in point(s)]
        minor=cut(gradients(xx,mm),range(2),omit).det();assert not minor.contains(0)
        hulls.append(box(minor))
        drift=[sum(mm[j+1]*xx[14+2*j+l] for j in range(7))/sum(mm) for l in (0,1)]
        field=f(xx[:14]+[v-drift[j%2] for j,v in enumerate(xx[14:])],mm,lam)
        generators=M([[field[j],clockwise(xx)[j]] for j in phase])
        determinant=generators.det();assert not determinant.contains(0)
        transverse.append(box(determinant))
    out=dict(polynomial=sha(path),normalized_interval=["-1","1"],nominal_tape=target["tape_sha"],
             target_levels=target["level_intervals"],target_midpoint_dyadic=[list(map(str,v.man_exp())) for v in center],
             phase=phase,invariant_residual=list(map(box,cap)),phase_minor_on_32_equal_cells=transverse,
             signed_chebyshev=[[v.str(80,more=True) for v in row] for row in series.tolist()],
             remainder=list(map(box,tail)),omitted=omit,minor_allowance="1e-7",minor_on_32_equal_cells=hulls)
    (ROOT/"family-levels.json").write_text(json.dumps(out,indent=2))
    print("target-wide H,J caps",*[float(v) for v in cap],"all 32 mean-minor boxes invertible",flush=True)
if __name__=="__main__":run()
