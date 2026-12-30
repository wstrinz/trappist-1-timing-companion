"""Verify physical all-seam corrections at the internal joins of the four common mass slabs."""
from endpoint_family_forcing import NodeInverse,signed_action
from family_forcing import ShootingSolve
from green_samples import sample
from spectral_seam import *

def joins():
    edges={F(c["center"])+sign*F(c["halfwidth"]) for k in range(72)
           for c in read(ROOT/"domain-cover"/f"{k:02}.json")["cells"] for sign in (-1,1)}
    return sorted(edges-{F(-1),F(1)})

def points(first,stop,grid=None):
    assert 0<=first<stop<=72
    ctx.prec=256;poly,pin=point_inputs();flow=NativeFlow(ROOT/"adm-2.graph",224,24,64,0)
    if grid is None:grid=joins()
    for k in range(first,stop):
        for s in grid:physical_point(k,s,poly,pin,flow)
        print("physical seam at mass joins",k,flush=True)
    flow.close()

def physical_values(s):
    pf=ROOT/"family-polynomial.json";pin=sha(pf);p=read(pf)
    xx=[a(sum(F(row[i])*s**j for j,row in enumerate(p["coefficients"]))) for i in range(28)]
    for i in phase:xx[i]=X[0][i]
    mm=m[:];mm[3]+=a(s)*delta
    nom=ROOT/"tight-nominal-root.json";lev=[v-A(w) for v,w in zip(invariants(xx,mm),read(nom)["level_intervals"])]
    seams=[];pins=[];ctrl=sha(ROOT/"native-controls.json");folder=ROOT/"spectral-points"/pin
    for k in range(72):
        f=folder/f"{k:02}-{s.numerator}_{s.denominator}.json";t=read(f)
        assert (t["panel"],F(t["normalized_mass"]),t["polynomial"],t["native"])==(k,s,pin,ctrl)
        assert len(t["signed"])==28;seams.append(vec(list(map(A,t["signed"]))));pins.append([f.name,sha(f)])
    info=dict(normalized_mass=str(s),mass_ratio=str(F("0.000013073")+s*F("1e-8")),
              polynomial=pin,levels=sha(nom),native=ctrl,seams=pins,panels=72)
    return seams,vec(lev),info

def score(s):
    s=F(s);assert s in joins()
    refs=[ROOT/"family-nodes"/f"{i:02}.json" for i in range(13)]
    node,=[i for i,p in enumerate(refs) if F(read(p)["normalized_mass"])==s]
    inv=NodeInverse(node);seams,levels,info=physical_values(s)
    Y,witness=signed_action(inv,levels,seams)
    out=dict(info,node=node,model=sha(inv.path),signed_defect_upper=box(Y),signed_witness=witness,
             method="signed inverse blocks")
    (ROOT/f"family-join-forcing-{node:02}.json").write_text(json.dumps(out,indent=2))
    print("all-panel signed correction at common mass join",s,float(Y),flush=True)

def probe(value):
    s=F(value);assert abs(s)<=1
    points(0,72,[s]);ctx.prec=512
    seams,levels,info=physical_values(s)
    ref=ROOT/"family-inverse-p36-ellipse-2_1.json";d=read(ref)
    assert d["certified"] and [sha(ROOT/"node-models"/f"{i:02}.json") for i in range(13)]==d["samples"]
    solver=ShootingSolve(d["samples"])
    # Carry exact dyadic midpoint data through the solve. The two inverse
    # norms bound physical interval radii without wrapping them through 72
    # successive images of axis-aligned boxes.
    mid={j:vec([v.mid() for v in block.entries()]) for j,block in enumerate([*seams,levels])}
    center,witness=solver.solve_values(a(s),mid)
    nodes=list(map(F,read(ROOT/"family-polynomial.json")["nodes"]))
    B,Bl=sample(a(s),nodes,solver.models)
    ds=max(v.rad() for block in seams for v in block.entries())
    dl=max(v.rad() for v in levels.entries())
    uncertainty=(B*ds+Bl*dl).upper()
    cap=(center+uncertainty).upper()
    component=A(witness["signed_newton_step"])+A(0,uncertainty)
    witness.update(signed_newton_step=box(component),absolute_lower=box(component.abs_lower()))
    out=dict(info,model_inverse=sha(ref),signed_defect_upper=box(cap),signed_witness=witness,
             method="midpoint solve and pointwise inverse norms",midpoint_upper=box(center),
             seam_inverse_upper=box(B),level_inverse_upper=box(Bl),physical_uncertainty_upper=box(uncertainty))
    folder=ROOT/"family-point-forcing";folder.mkdir(exist_ok=True)
    path=folder/f"{s.numerator}_{s.denominator}.json"
    tmp=path.with_suffix(f".{os.getpid()}.tmp");tmp.write_text(json.dumps(out,indent=2));tmp.replace(path)
    print("physical signed correction at normalized mass",s,float(cap),flush=True)

if __name__=="__main__":
    if sys.argv[1]=="points":points(*map(int,sys.argv[2:4]))
    elif sys.argv[1]=="probe":probe(sys.argv[2])
    else:score(sys.argv[1])
