"""Regional planar Jacobian and normal columns for any corrected family node."""
from native_flow import *
from node_inverse import node_state
from tempfile import TemporaryDirectory

def controls():
    with TemporaryDirectory() as directory:
        p=Path(directory)/"fixture.graph";p.write_text("1 6\nx 0\nx 1\nx 2\ns 0\ni 3\n* 1 4\n5\n")
        # y=(x0^(3/2)+3m/2)^(2/3), with x0=1 and m=1/4.
        flow=NativeFlow(p,192,16,24,3,"column-flow")
        b=[[A(1),A(1),A(0),A(2)],[a(".25"),A(0),A(1),A(-3)],[A(1),A(0),A(0),A(0)]]
        v=flow.jet(b)[0];flow.close();y=a("11/8")**a("2/3")
        for val,want in zip(v,[y,1/y.sqrt(),1/y.sqrt(),-1/y.sqrt()]):assert val.contains(want)
    c=read(ROOT/"native-controls.json")
    assert c["source"]==sha(ROOT/"interval_flow.cpp")
    (ROOT/"column-controls.json").write_text(json.dumps(dict(native=c["source"],builder=sha(ROOT/"build_columns.py"),
         binary=sha(ROOT/"column-flow"),planar=sha(ROOT/"adm-2.graph"),spatial=sha(ROOT/"adm-3.graph")),indent=2))
    print("three independent analytic derivatives passed",flush=True)

def run(node,mode,first,stop,order,steps):
    ctx.prec=224;state,mm,path=node_state(node);xx,t,angle=state
    ctrl=read(ROOT/"column-controls.json");assert sha(ROOT/"column-flow")==ctrl["binary"]
    radius=a("1e-15");width=a("1e-19");noise=A(0,radius.upper());md=mm[3]+A(0,width.upper())
    dim=2 if mode=="planar" else 3
    assert mode in ("planar","normal")
    graph=ROOT/f"adm-{dim}.graph";assert sha(graph)==ctrl["planar" if dim==2 else "spatial"]
    ids=list(range(30)) if dim==2 else [3*j+2 for j in range(14) if j not in phase]
    flow=NativeFlow(graph,160,order,steps,len(ids),"column-flow")
    folder=ROOT/"node-tapes"/f"{node:02}"/f"{mode}-{order}-{steps}";folder.mkdir(parents=True,exist_ok=True)
    for k in range(first,stop):
        dst=folder/f"{k:02}.json"
        if dst.exists():
            old=read(dst)
            assert old["node_sha"]==sha(path) and old["controls"]==sha(ROOT/"column-controls.json")
            continue
        x=[v if k==0 and i in phase else v+noise for i,v in enumerate(xx[k])]
        if dim==3:x=[z for i in range(0,28,2) for z in (x[i],x[i+1],A(0))]
        inp=x+[md,t+noise]
        y=flow.jet([[v]+[A(int(i==j)) for j in ids] for i,v in enumerate(inp)])
        if k==71 and dim==2:
            theta=angle+noise
            y=[list(col) for col in zip(*(rot(nominal_rot(col),theta.cos(),theta.sin()) for col in zip(*y)))]
        if dim==3:y=y[2::3]
        if dim==2 and k==71:
            ref=ROOT/f"corrected-J-{node:02}-00.json"
            if ref.exists():
                rr=read(ref);assert rr["node_sha"]==sha(path)
                assert all(v[1].overlaps(A(w)) for v,w in zip(y,rr["closing_column"]))
        out=dict(node=node,node_sha=sha(path),panel=k,mode=mode,controls=sha(ROOT/"column-controls.json"),
                 source=sha(ROOT/"node_tapes.py"),state_halfwidth="1e-15",mass_halfwidth="1e-19",
                 order=order,steps=steps,indices=ids,state=[box(row[0]) for row in y],
                 columns=[[box(v) for v in col] for col in list(zip(*y))[1:]])
        tmp=dst.with_suffix(".tmp");tmp.write_text(json.dumps(out));tmp.replace(dst)
        print("validated",node,k,mode,"max derivative radius",max(float(v.rad()) for row in y for v in row[1:]),flush=True)
    flow.close()
if __name__=="__main__":
    if sys.argv[1]=="controls":controls()
    else:run(int(sys.argv[1]),sys.argv[2],*map(int,sys.argv[3:7]))
