"""Apply the actual family inverse to all signed physical defects at a mass endpoint."""
from node_inverse import *
from family_forcing import signed_peak

def signed_action(inv,level_residual,seams):
    assert len(seams)==72
    proj=-cut(inv.ci,idx,[26,27])
    result=[b*proj*level_residual for b in inv.b[:-1]]+[cut(proj,[25,27],range(2))*level_residual]
    for k,rr in enumerate(seams):
        for j,w in enumerate(inv.weights(k)):result[j]+=w*rr
    return signed_peak(result[:-1],result[-1].entries())

def run(node):
    assert node in (0,12)
    inv=NodeInverse(node);state,mm,ref=node_state(node);xs,t,angle=state
    s=F(read(ref)["normalized_mass"]);assert abs(s)==1
    pf=ROOT/"family-polynomial.json";p=read(pf);coeff=p["coefficients"]
    # Exact rational evaluation exposes the tiny difference caused by storing
    # decimal coefficients of the mass interpolation.
    param=[a(sum(F(v)*s**j for j,v in enumerate(col))) for col in zip(*coeff)]
    for i in phase:param[i]=X[0][i]
    xx=[param[28*k:28*(k+1)] for k in range(72)]
    levpath=ROOT/"tight-nominal-root.json";levels=list(map(A,read(levpath)["level_intervals"]))
    residual=vec([v-u for v,u in zip(invariants(xx[0],mm),levels)])
    pins=[];seams=[];max_transfer=A(0);max_raw=A(0)
    for k in range(72):
        tp=ROOT/"corrected-tapes"/f"{node:02}"/f"{k:02}.json";tr=read(tp)
        assert tr["panel"]==k and tr["node_sha"]==sha(ref) and tr["native"]==sha(ROOT/"native-controls.json")
        cover=ROOT/"domain-cover"/f"{k:02}.json";cell,=[c for c in read(cover)["cells"] if abs(s-F(c["center"]))<=F(c["halfwidth"])]
        diskfile=ROOT/"complex-domains"/cell["file"];disk=read(diskfile);assert sha(diskfile)==cell["sha"]
        assert disk["polynomial"]==sha(pf) and disk["controls"]==sha(ROOT/"complex-controls.json") and disk["panel"]==k
        assert disk["graph"]==sha(ROOT/"adm-3.graph") and abs(s-F(disk["center"]))<F(disk["outer"])
        r=max([abs(v-w).upper() for v,w in zip(xx[k],xs[k])]+[abs(param[-2]-t).upper(),abs(param[-1]-angle).upper()])
        eta=a(disk["unknown_perturbation"]);assert r<eta
        cap=[A(v) for i,v in enumerate(disk["row_bounds"]) if i%3!=2]
        assert len(cap)==28 and disk["spatial_dimension"]==3
        # Cauchy's direction bound along the segment from polynomial input
        # to node input. The destination correction is known with its sign.
        dest=(k+1)%72
        widths=[(v*r/(eta-r)).upper() for v in cap];max_transfer=max(max_transfer,max(widths))
        rr=vec([A(v)+xs[dest][i]-xx[dest][i]+A(0,widths[i]) for i,v in enumerate(tr["residual"])])
        max_raw=max(max_raw,max(v.abs_upper() for v in rr.entries()))
        seams.append(rr)
        pins.append([sha(tp),sha(cover),sha(diskfile)])
    Y,witness=signed_action(inv,residual,seams)
    out=dict(node=node,normalized_mass=str(s),mass_ratio=str(F("0.000013073")+s*F("1e-8")),
             model=sha(inv.path),polynomial=sha(pf),reference=sha(ref),levels=sha(levpath),panels=72,
             signed_defect_upper=box(Y),signed_witness=witness,max_seam=box(max_raw),max_flow_transfer=box(max_transfer),tapes=pins,
             scope="All 72 signed seams and true invariant levels at one mass, with the family shooting inverse.")
    (ROOT/f"family-endpoint-forcing-{node:02}.json").write_text(json.dumps(out,indent=2))
    print("endpoint",s,"physical 72-panel signed correction",float(Y),"largest flow transfer",float(max_transfer),flush=True)

if __name__=="__main__":run(int(sys.argv[1]))
