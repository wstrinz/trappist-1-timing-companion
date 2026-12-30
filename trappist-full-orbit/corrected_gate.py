"""Validate all 72 point defects of a corrected endpoint and score their signed sum."""
from native_flow import *

def run(node, first, stop):
    path=ROOT/"family-nodes"/f"{node:02}.json";p=read(path)
    assert abs(F(p["normalized_mass"]))==1 and a(p["history"][-1]["correction"])<a("1e-20")
    xx=[list(map(a,row)) for row in p["knots"]]
    for j in phase:xx[0][j]=X[0][j]
    t=a(p["period"]);angle=a(p["angle"]);mm=m[:];mm[3]+=a(p["mass_offset"])
    folder=ROOT/"corrected-tapes"/f"{node:02}";folder.mkdir(parents=True,exist_ok=True)
    ctrl=read(ROOT/"native-controls.json")
    assert ctrl["graph"]==sha(ROOT/"adm-2.graph") and ctrl["source"]==sha(ROOT/"interval_flow.cpp")
    if first<stop:
        flow=NativeFlow(ROOT/"adm-2.graph",224,24,64,0)
        for k in range(first,stop):
            y=flow(xx[k]+[mm[3],t])
            if k==71:y=rot(nominal_rot(y),angle.cos(),angle.sin())
            rr=[v-w for v,w in zip(y,xx[(k+1)%72])]
            data=dict(panel=k,node_sha=sha(path),native=sha(ROOT/"native-controls.json"),residual=list(map(box,rr)))
            (folder/f"{k:02}.json").write_text(json.dumps(data))
        flow.close();return
    rr=[];tapes=[]
    for k in range(72):
        source=folder/f"{k:02}.json";q=read(source)
        assert (q["panel"],q["node_sha"],q["native"])==(k,sha(path),sha(ROOT/"native-controls.json"))
        rr.append(list(map(A,q["residual"])));tapes.append(sha(source))
    nom=read(ROOT/"tight-nominal-root.json")
    target=list(map(A,nom["level_intervals"]))
    lev=[v-w for v,w in zip(invariants(xx[0],mm),target)]
    R=read(ROOT/"bordered-score.json");rseam=A(R["seam_preconditioner_norm"]);rlevel=A(R["level_preconditioner_norm"])
    d,dt,da=Border().solve([[v.mid() for v in row] for row in rr],[v.mid() for v in lev])
    mid=max(vmax(d),dt.abs_upper(),da.abs_upper())
    uncertainty=rseam*max(v.rad().upper() for row in rr for v in row)+rlevel*max(v.rad().upper() for v in lev)
    Y=(mid+uncertainty).upper()
    out=dict(node_sha=sha(path),target_nominal_tape=nom["tape_sha"],target_levels=nom["level_intervals"],
             mass_offset=p["mass_offset"],tape_sha=tapes,preconditioner_norm_sha=sha(ROOT/"bordered-score.json"),
             seam_upper=box(vmax(rr)),level_defects=list(map(box,lev)),midpoint_action=box(mid),
             uncertainty=box(uncertainty),signed_action_upper=box(Y),historical_slack=score["exact_contraction_slack"],
             scope="Point residual bound only. Endpoint existence requires a regional derivative estimate.")
    (ROOT/f"corrected-gate-{node:02}.json").write_text(json.dumps(out,indent=2))
    print("corrected signed Y",node,float(Y),flush=True)
if __name__=="__main__":run(*map(int,sys.argv[1:4]))
