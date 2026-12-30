"""Bound the entire mass derivative of a panel Jacobian by interval polarization."""
from native_flow import *

def run(first,last):
    ctx.prec=224
    ctrl=read(ROOT/"native-controls.json");assert ctrl["source"]==sha(ROOT/"interval_flow.cpp")
    flow=NativeFlow(ROOT/"adm-3.graph",192,12,48,2)
    rho=a(score["rho"]);noise=A(0,rho.upper());unit=A(0,1);width=a("1e-19")
    folder=ROOT/"mixed-mass";folder.mkdir(exist_ok=True)
    for k in range(first,last):
        xx=[v if k==0 and i in phase else v+noise for i,v in enumerate(X[k])]
        spatial=[v for i in range(14) for v in (xx[2*i],xx[2*i+1],A(0))]
        inputs=[[v,unit,A(0)] for v in spatial]
        md=m[3]+A(0,width.upper())
        inputs.extend([[md,A(1),A(0)],[T+noise,unit,A(0)]])
        jet=flow.jet(inputs);ctx.cap=3
        if k==71:
            angle=S([noise,unit,A(0)])
            vals=[S(v) for v in jet]
            for i in range(0,42,3):
                vals[i:i+2]=rot(nominal_rot(vals[i:i+2]),angle.cos(),angle.sin())
            second=[v[2] for v in vals]
        else:second=[v[2] for v in jet]
        if k==0:
            mass=[S([v]) for v in m];mass[3]=S([md,A(1),A(0)])
            levels=invariants([S([v,unit,A(0)]) for v in xx],mass)
            second.extend(v[2] for v in levels)
        # The same ball contains c2(positive arbitrary shooting direction,
        # mass'=1) and c2(negative direction,mass'=1). Half their difference
        # is the mixed derivative. Zero shooting direction yields pure mass.
        mixed=[v.rad().upper() for v in second]
        pure=[2*v.abs_upper() for v in second]
        assert all(v.is_finite() for v in mixed+pure)
        out=dict(panel=k,mass_halfwidth="1e-19",radius=score["rho"],center=score["center"],
                 graph=sha(ROOT/"adm-3.graph"),source=ctrl["source"],coefficient=[v.str(40,more=True) for v in second],
                 mixed_operator_upper=box(max(mixed)),pure_mass_second_upper=box(max(pure)))
        (folder/f"{k:02}.json").write_text(json.dumps(out,indent=1))
        print("mixed mass",k,float(max(mixed)),float(max(pure)),flush=True)
    flow.close()
if __name__=="__main__":run(int(sys.argv[1]),int(sys.argv[2]))
