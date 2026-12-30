"""One exact input column tests the old bordered inverse at a corrected endpoint."""
from native_flow import *

def run(node,j):
    path=ROOT/"family-nodes"/f"{node:02}.json";p=read(path);mm=m[:];mm[3]+=a(p["mass_offset"])
    assert abs(F(p["normalized_mass"]))==1 and a(p["history"][-1]["correction"])<a("1e-20")
    ctrl=read(ROOT/"native-controls.json")
    assert ctrl["source"]==sha(ROOT/"interval_flow.cpp") and ctrl["graph"]==sha(ROOT/"adm-2.graph")
    x=list(map(a,p["knots"][71]));t=a(p["period"]);angle=a(p["angle"])
    flow=NativeFlow(ROOT/"adm-2.graph",224,18,64,1)
    _,d=flow(x+[mm[3],t],[A(int(i==j)) for i in range(28)]+[A(0),A(0)]);flow.close()
    d=rot(nominal_rot(d),angle.cos(),angle.sin())
    # Differentiating the incoming seam gives -e_j, and differentiating
    # panel 71 gives its actual flow column. All other entries vanish.
    rr=[[A(0)]*28 for _ in range(72)];rr[70][j]=A(-1);rr[71]=d
    z,dt,da=Border().solve(rr,[A(0),A(0)])
    # Border.solve returns -R times the supplied defect. Add the identity.
    z[71][j]+=1
    entries=[(v,k,i) for k,row in enumerate(z) for i,v in enumerate(row)]+[(dt,72,0),(da,73,0)]
    v,k,i=max(entries,key=lambda item:float(item[0].abs_lower()))
    assert v.is_finite()
    out=dict(node=node,source=sha(ROOT/"corrected_jacobian.py"),node_sha=sha(path),
             native=sha(ROOT/"native-controls.json"),input_knot=71,input_coordinate=j,output_knot=k,
             output_coordinate=i,signed_entry=box(v),lower=box(v.abs_lower()),
             excludes_sup_norm_contraction=bool(v.abs_lower()>1),closing_column=list(map(box,d)),
             algebra="Column of I-R DF at the corrected endpoint for the fixed bordered E36 preconditioner.")
    (ROOT/f"corrected-J-{node:02}-{j:02}.json").write_text(json.dumps(out,indent=1))
    print("old bordered contraction lower bound",node,k,i,float(v.abs_lower()),flush=True)
if __name__=="__main__":run(int(sys.argv[1]),int(sys.argv[2]))
