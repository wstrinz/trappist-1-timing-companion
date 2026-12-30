"""Refine a candidate against outward C0 tapes and the tightened E36 levels."""
from native_flow import *
from recenter import Shooting,advance

def refine(source,order,steps,iterations):
    checked=read(ROOT/"native-controls.json")
    assert checked["source"]==sha(ROOT/"interval_flow.cpp") and checked["graph"]==sha(ROOT/"adm-2.graph")
    targetfile=ROOT/"tight-nominal-root.json";nom=read(targetfile)
    target=list(map(A,nom["level_intervals"]))
    prior=read(source);mu=F(prior["mass_offset"]);mm=m[:];mm[3]+=a(mu)
    x=[[a(v) for v in row] for row in prior["knots"]]
    state=(x,a(prior["period"]),a(prior["angle"]))
    sh=Shooting(X);sh.target=[v.mid() for v in target]
    sh.correction(state,mm);sh.flow.close()
    flow=NativeFlow(ROOT/"adm-2.graph",224,order,steps,0)
    folder=ROOT/"precise-centers";folder.mkdir(exist_ok=True)
    history=[];tag=source.parent.name+"-"+source.stem
    for iteration in range(iterations):
        x,t,angle=state
        x=[[X[0][i] if k==0 and i in phase else a(number(z)) for i,z in enumerate(row)] for k,row in enumerate(x)]
        t=a(number(t));angle=a(number(angle));state=(x,t,angle)
        c,s=angle.cos(),angle.sin()
        defects=[]
        for k,row in enumerate(x):
            y=flow(row+[mm[3],t])
            if k==71:y=rot(nominal_rot(y),c,s)
            defects.append([v-w for v,w in zip(y,x[(k+1)%72])])
        levels=[v-w for v,w in zip(invariants(x[0],mm),target)]
        g=[M(28,1)]
        for k,r in enumerate(defects):
            w=sh.last_blocks[k]*g[-1]+vec([v.mid() for v in r])
            g.append(vec([v.mid() for v in w.entries()]))
        p=sh.last_reduced.solve(vec([-g[-1][i,0] for i in rows]+[-z.mid() for z in levels]))
        dx=[[(v.mid()) for v in (d*p+u).entries()] for d,u in zip(sh.last_basis[:-1],g[:-1])]
        size=max(vmax(dx),abs(p[25,0]),abs(p[27,0]))
        history.append(dict(correction=number(size),seam_upper=box(vmax(defects)),level_intervals=[box(z) for z in levels]))
        print("high-precision point",tag,iteration,float(size),float(vmax(defects)),flush=True)
        out=dict(mass_offset=str(mu),knots=[[number(v) for v in row] for row in x],period=number(t),angle=number(angle),
                 signed_tapes=[[v.str(55,more=True) for v in row] for row in defects],history=history,
                 gauge="use the two exact archived phase coordinates",source_sha=sha(source),target_sha=sha(targetfile),
                 proof_scope="outward point residuals; root and family require a regional inverse check")
        path=folder/f"{tag}.json";temp=path.with_suffix(".tmp")
        temp.write_text(json.dumps(out));temp.replace(path)
        if size<a("1e-24"):break
        state=advance(state,(dx,p[25,0].mid(),p[27,0].mid()),A(1))
    flow.close()
if __name__=="__main__":refine(Path(sys.argv[1]),*map(int,sys.argv[2:5]))
