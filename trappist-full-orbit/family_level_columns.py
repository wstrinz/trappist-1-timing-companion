"""Uniform physical derivative errors for the two fixed first integrals."""
from family_column_bound import cardinal_values,lebesgue,nodes_for
from spectral_seam import *

def run(radius):
    ctx.prec=256;r=F(radius);eta=F("1e-5");outer=F(2);assert 0<r<eta
    pf=ROOT/"family-polynomial.json";p=read(pf)
    coeff=[list(map(a,row[:28])) for row in p["coefficients"]]
    for j in phase:coeff[0][j]=X[0][j];assert all(row[j].is_zero() for row in coeff[1:])
    # Admit independent complex shooting perturbations about the mass graph.
    xx=[C(c[0])+rectangle(sum(v.abs_upper()*a(outer)**j for j,v in enumerate(c[1:],1))+a(eta))
        for c in zip(*coeff)]
    positions=[[C(0),C(0)]]+[xx[i:i+2] for i in range(0,14,2)]
    for i,pt in enumerate(positions):
        for other in positions[:i]:
            rr=sum((v-w)**2 for v,w in zip(pt,other));assert rr.real>0 or not rr.imag.contains(0)
    mm=list(map(C,m));mm[3]+=delta*rectangle(a(outer));assert not sum(mm).contains(0)
    Mrow=[abs(v).upper() for v in invariants(xx,mm)]
    n=37;nodes,W,factor=weights(n,outer,nodes_for(n));leb=lebesgue(W)
    base=nodes_for(13);models=[];pins=[]
    for j in range(13):
        fpath=ROOT/"node-models"/f"{j:02}.json";doc=read(fpath)
        assert doc["node_sha"]==sha(ROOT/"family-nodes"/f"{j:02}.json");pins.append(sha(fpath))
        models.append(M([list(map(a,row)) for row in doc["levels"]]))
    errors=[A(0),A(0)];noise=A(0,a(r).upper())
    for z in nodes:
        s=a(z);x=coeff[-1]
        for row in reversed(coeff[:-1]):x=[v+s*w for v,w in zip(row,x)]
        x=[v if j in phase else v+noise for j,v in enumerate(x)]
        mm=m[:];mm[3]+=delta*s
        true=gradients(x,mm)
        approx=sum((w*v for w,v in zip(cardinal_values(z,base),models)),M(2,28))
        for i in range(2):
            e=sum((true[i,j]-approx[i,j]).abs_upper() for j in range(28) if j not in phase)
            errors[i]=max(errors[i],e.upper())
    cap=[(leb*v+a(factor/(eta-r))*w).upper() for v,w in zip(errors,Mrow)]
    dest=ROOT/"family-level-derivatives.json"
    dest.write_text(json.dumps(dict(polynomial=sha(pf),models=pins,radius=str(r),normalized_interval=["-1","1"],
        row_upper=list(map(box,cap)),max_sample=list(map(box,errors)),n=n,lebesgue=box(leb),
        factor=str(factor),complex_direction_radius=str(eta),complex_level_cap=list(map(box,Mrow))),indent=2))
    print("full-range physical H,J derivative error",*[float(v) for v in cap],flush=True)

if __name__=="__main__":run(sys.argv[1])
