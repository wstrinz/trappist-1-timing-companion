"""Validate fibers around the tangent line based at the exact nominal orbit."""
from native_flow import *
from local_certificate import exact_lower

def reference():
    src=ROOT/"tight-nominal/26-64-0.json"
    assert sha(src)=="5076514ca6f6bb28f64633a00e509a6439f16ca27c9b12080e3035245a9e6669"
    data=read(src);eps=A(0,A(data["distance"]).upper())
    xx=[[X[k][i] if k==0 and i in chart["anchors"] else a(z)+eps
         for i,z in enumerate(row)] for k,row in enumerate(data["predictor"])]
    pred=read(ROOT/"predictor.json")
    slope=[list(map(a,row)) for row in pred["knot_slope"]]
    assert all(slope[0][i].is_zero() for i in phase)
    return xx,a(data["period"])+eps,slope,a(pred["period_slope"]),a(pred["angle_slope"])

def run(first,stop):
    w=a("1e-19");mu=A(0,w.upper())
    xx,tt,s,ts,angs=reference();folder=ROOT/"affine-cell";folder.mkdir(exist_ok=True)
    ctrl=read(ROOT/"native-controls.json");graph=ROOT/"adm-2.graph"
    assert ctrl["source"]==sha(ROOT/"interval_flow.cpp") and ctrl["graph"]==sha(graph)
    if first<stop:
        flow=NativeFlow(graph,224,18,64,1)
        for k in range(first,stop):
            path=[v+mu*d for v,d in zip(xx[k],s[k])]
            y,d=flow(path+[m[3]+mu,tt+mu*ts],[delta*v for v in s[k]]+[delta,delta*ts])
            if k==71:
                theta=mu*angs;c,si=theta.cos(),theta.sin()
                y=rot(nominal_rot(y),c,si);d=rot(nominal_rot(d),c,si)
                d=[v+delta*angs*z for v,z in zip(d,clockwise(y))]
            col=[v/delta-z for v,z in zip(d,s[(k+1)%72])]
            data=dict(panel=k,source=sha(ROOT/"affine_cell.py"),predictor=sha(ROOT/"predictor.json"),slope=list(map(box,col)))
            if k==0:
                mm=m[:];mm[3]+=mu
                data["levels"]=[box(v) for v in (gradients(path,mm)*vec(s[0]+[A(1)])).entries()]
            (folder/f"{k:02}.json").write_text(json.dumps(data))
            print("affine path derivative",k,float(max(v.abs_upper() for v in col)),flush=True)
        flow.close();return
    tapes=[read(folder/f"{k:02}.json") for k in range(72)]
    assert all((d["panel"],d["source"],d["predictor"])==(k,sha(ROOT/"affine_cell.py"),sha(ROOT/"predictor.json")) for k,d in enumerate(tapes))
    dr=[list(map(A,d["slope"])) for d in tapes];dl=list(map(A,tapes[0]["levels"]))
    z,et,ea=Border().solve([[v.mid() for v in row] for row in dr],[v.mid() for v in dl])
    R=read(ROOT/"bordered-regional-mixed.json");sw=A(R["seam_preconditioner_norm"]);lw=A(R["level_preconditioner_norm"])
    action=max(vmax(z),et.abs_upper(),ea.abs_upper())+sw*max(v.rad().upper() for row in dr for v in row)+lw*max(v.rad().upper() for v in dl)
    rho=a(score["rho"]);trials=[]
    for i in range(10,0,-1):
        width=(w*i/10).lower()
        dist=max([abs(v-x).upper()+width*abs(d).upper() for row,base,sl in zip(xx,X,s)
                  for v,x,d in zip(row,base,sl)]+[abs(tt-T).upper()+width*abs(ts).upper(),width*abs(angs).upper()])
        r=(a(".999")*(rho-dist)).lower()
        q=(A(R["unweighted_upper"])+sw*A(R["cross_mass"])*width).upper()
        slack=(r*(1-q)-action*width).lower()
        trials.append(dict(width=box(width),q=box(q),radius=box(r),slack=box(slack)))
        if r>0 and q<1 and slack>0:break
    ok=r>0 and q<1 and slack>0
    out=dict(uniform_existence=[trials[-1]] if ok else [],trials=trials,center=score["center"],
             base_jacobian=sha(ROOT/"bordered-regional-mixed.json"),directional_residual=box(action),
             tapes=[sha(folder/f"{k:02}.json") for k in range(72)])
    (ROOT/"bordered-regional-affine.json").write_text(json.dumps(out,indent=2))
    print("affine cell",ok,float(width),float(action),float(slack),flush=True)
if __name__=="__main__":run(*map(int,sys.argv[1:3]))
