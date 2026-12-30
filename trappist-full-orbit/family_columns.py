"""Validated state, period and angle derivatives on real mass interpolation nodes."""
from native_flow import *
from math import cos,pi
import os
import re
from functools import lru_cache
from verify_record import mixed_solver_control

def publish_column(dst,out):
    tmp=dst.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(out))
    try:
        # These integrations run inside WSL. An advisory lock protects the
        # short publication step; process exit releases it after any failure.
        import fcntl
        with (dst.parent/".column-write.lock").open("a+b") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if dst.exists():
                other=read(dst)
                for key in ("panel","index","n","normalized_mass","mode","state_radius","polynomial","controls","order","steps"):
                    assert other[key]==out[key]
            else:tmp.replace(dst)
    finally:tmp.unlink(missing_ok=True)

@lru_cache(maxsize=96)
def nodes_for(n):
    assert n>=5
    base=[F(read(ROOT/"family-nodes"/f"{j:02}.json")["normalized_mass"]) for j in range(13)]
    if n==13:return base
    scale=1<<32
    grid=[F(round(cos(pi*j/(n-1))*scale),scale) for j in range(n)]
    if (n-1)%12==0:grid[::(n-1)//12]=base
    assert grid==[-s for s in reversed(grid)] and len(set(grid))==n
    return grid

def column_folder(k,n,mode,radius,order,steps,b,h,mixed=False):
    cell="" if (b,h)==(0,1) else "-cell-"+"-".join(str(v).replace("/","_") for v in (b,h))
    variant="-mixed" if mixed else ""
    return ROOT/"family-columns"/f"{mode}-{n}-{radius}-{order}-{steps}{variant}{cell}"/f"{k:02}"

def available_columns(k,mode,radius,order,steps,mixed):
    variant="-mixed" if mixed else ""
    pattern=rf"{mode}-(\d+)-{re.escape(radius)}-{order}-{steps}{variant}(?:-cell-(-?\d+(?:_\d+)?)-(\d+(?:_\d+)?))?"
    by_mass={}
    for folder in (ROOT/"family-columns").glob(f"{mode}-*-{radius}-{order}-{steps}*/{k:02}"):
        match=re.fullmatch(pattern,folder.parent.name)
        if match is None:continue
        count,center,half=match.groups()
        b=F(center.replace("_","/")) if center else F(0)
        h=F(half.replace("_","/")) if half else F(1)
        for i,t in enumerate(nodes_for(int(count))):
            tape=folder/f"{i:03}.json"
            if tape.is_file():by_mass.setdefault(b+h*t,tape)
    return by_mass

def sweep(k,n,first,stop,mode,radius,order,steps,center="0",half="1",compact=False,directed=False,mixed=False):
    assert mode in ("planar","normal") and 0<=first<stop<=n
    ctx.prec=224
    path=ROOT/"family-polynomial.json";p=read(path)
    poly=[list(map(a,row)) for row in p["coefficients"]];src=sha(path)
    for j in phase:poly[0][j]=X[0][j];assert all(row[j].is_zero() for row in poly[1:])
    ctrl=read(ROOT/"column-controls.json");assert ctrl["binary"]==sha(ROOT/"column-flow")
    dim=2 if mode=="planar" else 3
    graph=ROOT/f"adm-{dim}.graph";assert sha(graph)==ctrl["planar" if dim==2 else "spatial"]
    ids=list(range(28))+[29] if dim==2 else [3*j+2 for j in range(14)]
    if directed:
        ac=read(ROOT/"directed-arithmetic-controls.json")
        assert ac["physical_control"]==sha(ROOT/"directed-column-controls.json")
        assert ac["header"]==sha(ROOT/"directed_columns.hpp") and ac["binary"]==sha(ROOT/"directed-column-flow")
    assert not (mixed and directed)
    if mixed:mixed_pin=mixed_solver_control()
    binary="binary64-wide-column-flow" if mixed else ("directed-column-flow" if directed else ("odd-column-flow" if compact else "column-flow"))
    if compact:
        assert mode=="normal"
        og=read(ROOT/"odd-graph-controls.json")
        assert og["independent"]==sha(ROOT/"column-controls.json") and og["graph"]==sha(ROOT/"adm-normal-columns.graph")
        assert og["binary"]==sha(ROOT/"odd-column-flow") and og["generator"]==sha(ROOT/"odd_graph.py")
        flow=NativeFlow(ROOT/"adm-normal-columns.graph",160,order,steps,0,binary)
    else:flow=NativeFlow(graph,160,order,steps,len(ids),binary)
    nodes=nodes_for(n);r=F(radius);assert 0<r<=F("1e-15");noise=A(0,a(r).upper())
    b,h=F(center),F(half);assert h>0 and abs(b)+h<=1
    folder=column_folder(k,n,mode,radius,order,steps,b,h,mixed);folder.mkdir(parents=True,exist_ok=True)
    by_mass=available_columns(k,mode,radius,order,steps,mixed)
    for j in range(first,stop):
        z=b+h*nodes[j];s=a(z);dst=folder/f"{j:03}.json"
        if dst.exists():
            old=read(dst);assert old["polynomial"]==src and old["normalized_mass"]==str(z)
            continue
        previous=by_mass.get(z)
        if previous is not None and not (n==13 and k==71 and j in (0,12) and dim==2 and (b,h)==(0,1)):
            old=read(previous)
            assert (old["panel"],old["normalized_mass"],old["polynomial"],old["controls"],old["state_radius"],old["mode"],old["order"],old["steps"])==(k,str(z),src,sha(ROOT/"column-controls.json"),str(r),mode,order,steps)
            assert ("mixed_control" in old)==mixed
            if mixed:assert old["mixed_control"]==mixed_pin
            publish_column(dst,dict(old,n=n,index=j,reused=sha(previous)))
            continue
        def val(i):
            v=poly[-1][i]
            for row in reversed(poly[:-1]):v=v*s+row[i]
            return v
        xx=[val(28*k+i)+(A(0) if k==0 and i in phase else noise) for i in range(28)]
        parameters=[m[3]+s*delta,val(-2)+noise]
        if compact:
            basis=[A(int(i==j)) for j in range(14) for i in range(14)]
            yy=flow(xx+basis+parameters)
            columns=[yy[28+14*j:42+14*j] for j in range(14)]
        else:
            if dim==3:xx=[v for i in range(0,28,2) for v in (xx[i],xx[i+1],A(0))]
            inp=xx+parameters
            y=flow.jet([[v]+[A(int(i==q)) for q in ids] for i,v in enumerate(inp)])
            if dim==2 and k==71:
                theta=val(-1)+noise;y=[list(row) for row in zip(*(rot(nominal_rot(col),theta.cos(),theta.sin()) for col in zip(*y)))]
            if dim==3:y=y[2::3]
            columns=list(zip(*y))[1:]
            if dim==2:columns.append(clockwise([row[0] for row in y]) if k==71 else [A(0)]*28)
        if n==13 and k==71 and j in (0,12) and dim==2 and (b,h)==(0,1):
            ref=read(ROOT/f"corrected-J-{j:02}-00.json");st=read(ROOT/"family-nodes"/f"{j:02}.json")
            # The point control must lie inside the sampled coordinate box.
            assert all(abs(val(28*k+i)-a(v))<a(r) for i,v in enumerate(st["knots"][k]))
            assert abs(val(-2)-a(st["period"]))<a(r) and abs(val(-1)-a(st["angle"]))<a(r)
            assert all(v.overlaps(A(w)) for v,w in zip(columns[0],ref["closing_column"]))
        out=dict(panel=k,index=j,n=n,normalized_mass=str(z),mode=mode,state_radius=str(r),
                 polynomial=src,controls=sha(ROOT/"column-controls.json"),order=order,steps=steps,
                 columns=[[v.str(55,more=True) for v in col] for col in columns])
        if compact:out["odd_graph_control"]=sha(ROOT/"odd-graph-controls.json")
        if directed:out["directed_control"]=sha(ROOT/"directed-arithmetic-controls.json")
        if mixed:out["mixed_control"]=mixed_pin
        publish_column(dst,out)
        print("validated family columns",k,j,mode,"radius",max(float(v.rad()) for col in columns for v in col),flush=True)
    flow.close()
if __name__=="__main__":
    sweep(*map(int,sys.argv[1:5]),sys.argv[5],sys.argv[6],*map(int,sys.argv[7:9]),
          *[v for v in sys.argv[9:] if not v.startswith("--")],compact="--odd-graph" in sys.argv[9:],
          directed="--directed" in sys.argv[9:],mixed="--mixed" in sys.argv[9:])
