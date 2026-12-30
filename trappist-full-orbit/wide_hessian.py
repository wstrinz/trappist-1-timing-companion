"""Uniform Hessian in a shooting norm that scales the shared mass by 1e-6."""
from native_flow import *

def run(first, stop):
    ctrl=read(ROOT/"native-controls.json")
    assert ctrl["source"]==sha(ROOT/"interval_flow.cpp")
    graph=ROOT/"adm-3.graph"
    assert sha(graph)==read(ROOT/"mixed-mass/00.json")["graph"]
    ctx.prec=224
    flow=NativeFlow(graph,192,12,48,2)
    unit=A(0,1);scale=a("1e-6");r=a("1e-9")
    noise=A(0,r.upper());massnoise=A(0,(r*scale).upper())
    folder=ROOT/"wide-hessian";folder.mkdir(exist_ok=True)
    for k in range(first,stop):
        xx=[x if k==0 and i in phase else x+noise for i,x in enumerate(X[k])]
        spatial=[v for i in range(14) for v in (xx[2*i],xx[2*i+1],A(0))]
        md=S([m[3]+massnoise,unit*scale,A(0)])
        jet=flow.jet([[v,unit,A(0)] for v in spatial]+[[md[i] for i in range(3)],[T+noise,unit,A(0)]])
        ctx.cap=3
        vals=[S(row) for row in jet]
        if k==71:
            ang=S([noise,unit,A(0)])
            for i in range(0,42,3):
                vals[i:i+2]=rot(nominal_rot(vals[i:i+2]),ang.cos(),ang.sin())
        if k==0:
            mm=[S([v]) for v in m];mm[3]=md
            vals.extend(invariants([S([v,unit,A(0)]) for v in xx],mm))
        # H(u,v) = 2*(c2((u+v)/2)-c2((u-v)/2)). Both directions
        # belong to the weighted unit cube even when u,v are independent.
        bounds=[(4*v[2].rad()).upper() for v in vals]
        assert all(v.is_finite() for v in bounds)
        out=dict(panel=k,center=score["center"],state_halfwidth="1e-9",mass_scale="1e-6",
                 hessian=[box(v) for v in bounds],source=ctrl["source"],graph=sha(graph))
        (folder/f"{k:02}.json").write_text(json.dumps(out,indent=1))
        print("weighted Hessian",k,float(max(bounds)),flush=True)
    flow.close()
if __name__=="__main__":run(int(sys.argv[1]),int(sys.argv[2]))
