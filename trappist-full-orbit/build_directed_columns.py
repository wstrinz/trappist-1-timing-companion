"""Benchmark a directed extended-precision enclosure against the pinned Arb columns."""
from native_flow import *
from tempfile import TemporaryDirectory
from time import monotonic
import ast,os

BRIDGE=r"""
struct RealBall {arb_t x;RealBall(){arb_init(x);}~RealBall(){arb_clear(x);}};
"""
CONVERSION=r"""
bool read_directed(ci_ptr x,int p){
    RealBall b;if(!read_ball(b.x,p))return false;*x=ci_bounds(b.x);return true;
}
void print_directed(ci_srcptr x){
    RealBall l,h,b;ci_to_arb(l.x,x->lo);ci_to_arb(h.x,x->hi);arb_union(b.x,l.x,h.x,256);print_ball(b.x);
}
"""
def compile_solver():
    native=ROOT/"interval_flow.cpp";old=read(ROOT/"column-controls.json")
    assert sha(native)==old["native"] and sha(ROOT/"build_columns.py")==old["builder"]
    body=native.read_text()
    code=ast.parse((ROOT/"build_columns.py").read_text())
    changes,=[ast.literal_eval(v.value) for v in code.body if isinstance(v,ast.Assign) and getattr(v.targets[0],"id","")=="changes"]
    for a0,b0 in changes:assert body.count(a0)==1;body=body.replace(a0,b0)
    head,body=body.split("struct Ball {",1)
    engine,rest=body.split("bool read_ball(",1);realio,main=rest.split("int main(",1)
    engine=("struct Ball {"+engine).replace("arb_","ci_").replace("n>42","n>224")
    realio=("bool read_ball("+realio).replace("Ball lo,hi;","RealBall lo,hi;")
    main=("int main("+main).replace("arb_","ci_").replace("read_ball(","read_directed(").replace("print_ball(","print_directed(")
    main=main.replace("Engine en(","set_directed_rounding();Engine en(")
    prefix=Path(os.environ.get("FLINT_PREFIX",Path.home()/"local"))
    with TemporaryDirectory() as folder:
        src=Path(folder)/"directed.cpp"
        src.write_text(head+'#include "directed_columns.hpp"\n'+engine+BRIDGE+realio+CONVERSION+main)
        subprocess.run(["g++","-std=c++17","-O3","-fno-fast-math","-frounding-math","-ffp-contract=off",
                        "-I"+str(ROOT),"-I"+str(prefix/"include"),str(src),"-L"+str(prefix/"lib"),
                        "-Wl,-rpath,"+str(prefix/"lib"),"-lflint","-lmpfr","-lgmp","-o",str(ROOT/"directed-column-flow")],check=True)

def fixture():
    ref=read(ROOT/"family-columns/planar-13-1e-16-16-40/71/006.json")
    pp=ROOT/"family-polynomial.json";p=read(pp);assert sha(pp)==ref["polynomial"]
    values=list(map(a,p["coefficients"][0]));noise=A(0,a("1e-16").upper())
    state=[v+noise for v in values[71*28:72*28]];tt=values[-2]+noise;angle=values[-1]+noise
    ids=list(range(28))+[29]
    flow=NativeFlow(ROOT/"adm-2.graph",160,16,40,len(ids),"directed-column-flow")
    before=monotonic()
    y=flow.jet([[v]+[A(int(j==i)) for i in ids] for j,v in enumerate(state+[m[3],tt])])
    flow.close();elapsed=monotonic()-before
    yy=[rot(nominal_rot(c),angle.cos(),angle.sin()) for c in zip(*y)]
    columns=yy[1:]+[clockwise(yy[0])];maxrow=A(0)
    model=read(ROOT/"node-models/06.json")
    for i,row in enumerate(model["matrix"][71]):
        point=list(map(a,row))+[a(model["time"][71][i]),a(model["angle"][i])]
        maxrow=max(maxrow,sum((col[i]-v).abs_upper() for col,v in zip(columns,point)).upper())
    assert all(x.overlaps(A(w)) for c,refcol in zip(columns,ref["columns"],strict=True) for x,w in zip(c,refcol,strict=True))
    out=dict(header=sha(ROOT/"directed_columns.hpp"),builder=sha(ROOT/"build_directed_columns.py"),binary=sha(ROOT/"directed-column-flow"),
             independent=sha(ROOT/"column-controls.json"),point_control=sha(ROOT/"family-columns/planar-13-1e-16-16-40/71/006.json"),
             panel=71,all_columns=30,max_point_error=box(maxrow),seconds=elapsed)
    (ROOT/"directed-column-controls.json").write_text(json.dumps(out,indent=2))
    print("directed physical matrix at closing center, time",elapsed,"s, model error",float(maxrow),flush=True)

if __name__=="__main__":compile_solver();fixture()
