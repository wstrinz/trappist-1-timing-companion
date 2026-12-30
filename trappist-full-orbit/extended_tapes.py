"""Additional interval columns for the released scale, mass forcing and normal return."""
from native_flow import *
from nominal_inverse import SCRATCH,iv

def run(mode,first,last):
    ctrl=read(ROOT/"native-controls.json")
    assert ctrl["source"]==sha(ROOT/"interval_flow.cpp") and ctrl["graph"]==sha(ROOT/"adm-2.graph")
    pred=read(ROOT/"predictor.json");rho=a(score["rho"]);eps=A(0,rho.upper())
    dim=3 if mode=="normal0" else 2
    graph=ROOT/f"adm-{dim}.graph";flow=NativeFlow(graph,224,18,64,1)
    dest=ROOT/"extended-tapes";dest.mkdir(exist_ok=True)
    for j in range(first,last):
        k=j if mode=="tangent" else 0
        if mode=="normal0" and j in phase:continue
        x=[v if k==0 and i in (chart["anchors"] if mode=="tangent" else phase) else v+eps for i,v in enumerate(X[k])]
        mass=m[3] if mode=="tangent" else m[3]+A(0,a("1e-19").upper())
        if mode=="normal0":
            x=[w for i in range(14) for w in (x[2*i],x[2*i+1],A(0))]
            direction=[A(int(i==3*j+2)) for i in range(42)]+[A(0),A(0)]
        elif mode=="planar0":
            direction=[A(int(i==j)) for i in range(28)]+[A(int(j==29)),A(int(j==28))]
        elif mode=="tangent":
            direction=[delta*a(v) for v in pred["knot_slope"][k]]+[delta,delta*a(pred["period_slope"])]
        else:raise ValueError(mode)
        y,d=flow(x+[mass,T+eps],direction)
        if k==71:
            y,d=nominal_rot(y),nominal_rot(d)
            d=[v+delta*a(pred["angle_slope"])*w for v,w in zip(d,clockwise(y))]
        if mode=="tangent":
            d=[v/delta-a(w) for v,w in zip(d,pred["knot_slope"][(k+1)%72])]
        if mode=="normal0":
            assert all(z.contains(0) for z in y[2::3])
            d=d[2::3]
        assert all(v.is_finite() for v in y+d)
        out=dict(mode=mode,index=j,panel=k,center=score["center"],rho=score["rho"],graph=sha(graph),
                 native_source=ctrl["source"],predictor_sha=sha(ROOT/"predictor.json"),mass_halfwidth="0" if mode=="tangent" else "1e-19",
                 state=[v.str(65,more=True) for v in y],column=[v.str(65,more=True) for v in d])
        (dest/f"{mode}-{j:02}.json").write_text(json.dumps(out,indent=1))
        print(mode,j,float(max(v.abs_upper() for v in d)),flush=True)
    flow.close()
if __name__=="__main__":run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
