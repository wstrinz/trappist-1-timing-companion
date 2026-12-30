"""Build and check a binary64 endpoint solver for physical variational bounds."""
import os
import re
import ast
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import subprocess
import build_directed_columns as builder
from native_flow import ROOT,NativeFlow,A,a,m,read,sha,rot,nominal_rot,clockwise,box,json

def binary64_source(text):
    text=text.replace("long double","double").replace("mpfr_get_ld","mpfr_get_d").replace("mpfr_set_ld","mpfr_set_d")
    return re.sub(r"(?<=[0-9.])L\b","",text)

WIDE_UPDATE=r"""
struct WideState {
    long double lo,hi;
    void add(Interval v){
        volatile long double lower=lo+static_cast<long double>(v.lo);
        volatile long double negative_upper=(-hi)-static_cast<long double>(v.hi);
        lo=lower; hi=-negative_upper;
    }
    Interval enclosure() const{
        volatile double lower=static_cast<double>(lo);
        volatile double negative_upper=static_cast<double>(-hi);
        return finite_box(lower,-negative_upper);
    }
};
"""

def replace_once(src,old,new):
    assert src.count(old)==1,old
    return src.replace(old,new)

def engine_source():
    old=read(ROOT/"column-controls.json")
    assert old["native"]==sha(ROOT/"interval_flow.cpp") and old["builder"]==sha(ROOT/"build_columns.py")
    native=(ROOT/"interval_flow.cpp").read_text()
    syntax=ast.parse((ROOT/"build_columns.py").read_text())
    changes,=[ast.literal_eval(v.value) for v in syntax.body if isinstance(v,ast.Assign) and getattr(v.targets[0],"id","")=="changes"]
    for before,after in changes:native=replace_once(native,before,after)
    head,native=native.split("struct Ball {",1)
    engine,rest=native.split("bool read_ball(",1);io,main=rest.split("int main(",1)
    engine=("struct Ball {"+engine).replace("arb_","ci_").replace("n>42","n>224")
    io=("bool read_ball("+io).replace("Ball lo,hi;","RealBall lo,hi;")
    main=("int main("+main).replace("arb_","ci_").replace("read_ball(","read_directed(").replace("print_ball(","print_directed(")
    main=replace_once(main,"Engine en(","set_directed_rounding();Engine en(")
    engine=replace_once(engine,"const Ball& h,int depth)","const Ball& h,int depth,std::vector<WideState>& state)")
    engine=engine.replace("step(init,half,depth+1)","step(init,half,depth+1,state)")
    engine=replace_once(engine,"tube=init,pad(count),sum(count)","tube=init,pad(count)")
    engine=replace_once(engine,"for(int k=0;k<order;k++)\n            ci_add(sum[i].x,sum[i].x,at(i/dirs,i%dirs,k),prec);",
                        "for(int k=1;k<order;k++) state[i].add(*at(i/dirs,i%dirs,k));")
    engine=replace_once(engine,"ci_add(init[i].x,sum[i].x,at(i/dirs,i%dirs,order),prec);",
                        "state[i].add(*at(i/dirs,i%dirs,order)); *init[i].x=state[i].enclosure();")
    main=replace_once(main,"for(int i=0;i<steps;i++)en.step(init,h,0);",
                      """std::vector<WideState> state(en.n*en.dirs);
            for(size_t i=0;i<state.size();i++)state[i]={init[i].x->lo,init[i].x->hi};
            for(int i=0;i<steps;i++)en.step(init,h,0,state);""")
    return head+'#include "directed_columns.hpp"\n'+engine+builder.BRIDGE+io+builder.CONVERSION+main

def compile_checked():
    extended=read(ROOT/"directed-column-controls.json")
    assert extended["builder"]==sha(ROOT/"build_directed_columns.py")
    assert extended["header"]==sha(ROOT/"directed_columns.hpp")
    prefix=Path(os.environ.get("FLINT_PREFIX",Path.home()/"local"))
    with TemporaryDirectory(dir=ROOT) as tmp:
        stage=Path(tmp)
        header=binary64_source((ROOT/"directed_columns.hpp").read_text()).replace("digits==64","digits==53").replace("0x1p-65","0x1p-54")
        check="if((_mm_getcsr() & ((1u<<15)|(1u<<6)))!=0)throw std::runtime_error(\"disabled subnormals\");"
        header="#include <xmmintrin.h>\n"+header.replace("volatile double one=",check+"\n    volatile double one=")
        (stage/"directed_columns.hpp").write_text(header+WIDE_UPDATE)
        source=stage/"arithmetic.cpp"
        test=binary64_source((ROOT/"directed_arithmetic_check.cpp").read_text())
        test=replace_once(test,"for(int i=0;i<4000;i++){",
            """WideState acc={1.,1.}; Exact exact,term;arb_one(exact.x);
    for(int i=0;i<4000;i++){
        double value=number();acc.add({value,value});ci_to_arb(term.x,value);
        arb_add(exact.x,exact.x,term.x,384);check(acc.enclosure(),exact.x);""")
        source.write_text(test)
        def compile(src,exe):
            subprocess.run(["g++","-std=c++17","-O3","-fno-fast-math","-frounding-math","-ffp-contract=off",
                            "-I"+str(prefix/"include"),str(src),"-L"+str(prefix/"lib"),"-Wl,-rpath,"+str(prefix/"lib"),
                            "-lflint","-lmpfr","-lgmp","-o",str(exe)],check=True)
        compile(source,stage/"check")
        subprocess.run([str(stage/"check")],check=True)
        src=stage/"columns.cpp";src.write_text(engine_source())
        compile(src,stage/"solver")
        (stage/"solver").replace(ROOT/"binary64-wide-column-flow")
        return sha(stage/"directed_columns.hpp")

def physical_check():
    folder=ROOT/"family-columns/planar-13-1e-16-16-40/71"
    ref=read(folder/"006.json")
    poly=ROOT/"family-polynomial.json";assert ref["polynomial"]==sha(poly)
    values=list(map(a,read(poly)["coefficients"][0]))
    noise=A(0,a("1e-16").upper())
    angle=values[-1]+noise
    inputs=[v+noise for v in values[71*28:72*28]]+[m[3],values[-2]+noise]
    cols=[*range(28),29]
    flow=NativeFlow(ROOT/"adm-2.graph",160,16,40,len(cols),"binary64-wide-column-flow")
    start=monotonic()
    y=flow.jet([[v]+[A(int(j==i)) for i in cols] for j,v in enumerate(inputs)])
    flow.close();elapsed=monotonic()-start
    yy=[rot(nominal_rot(c),angle.cos(),angle.sin()) for c in zip(*y)]
    columns=yy[1:]+[clockwise(yy[0])]
    assert all(x.overlaps(A(w)) for col,other in zip(columns,ref["columns"],strict=True) for x,w in zip(col,other,strict=True))
    model=read(ROOT/"node-models/06.json")
    error=max(sum((col[i]-a(v)).abs_upper() for col,v in zip(columns,row+[model["time"][71][i],model["angle"][i]],strict=True)).upper()
              for i,row in enumerate(model["matrix"][71]))
    return dict(seconds=elapsed,point_error=box(error),reference=sha(folder/"006.json"),polynomial=sha(poly),
                graph=sha(ROOT/"adm-2.graph"),model=sha(ROOT/"node-models/06.json"),columns=30)

def normal_check():
    ctrl=read(ROOT/"odd-graph-controls.json")
    graph=ROOT/"adm-normal-columns.graph"
    assert ctrl["graph"]==sha(graph) and ctrl["independent"]==sha(ROOT/"column-controls.json")
    refpath=ROOT/"family-columns/normal-13-1e-16-14-32/71/006.json"
    ref=read(refpath);p=ROOT/"family-polynomial.json";assert ref["polynomial"]==sha(p)
    values=list(map(a,read(p)["coefficients"][0]));noise=A(0,a("1e-16").upper())
    basis=[A(int(i==j)) for j in range(14) for i in range(14)]
    flow=NativeFlow(graph,160,14,32,0,"binary64-wide-column-flow")
    y=flow([v+noise for v in values[71*28:72*28]]+basis+[m[3],values[-2]+noise]);flow.close()
    columns=[y[28+14*j:42+14*j] for j in range(14)]
    assert all(x.overlaps(A(w)) for col,other in zip(columns,ref["columns"],strict=True) for x,w in zip(col,other,strict=True))
    return dict(reference=sha(refpath),odd_graph=sha(ROOT/"odd-graph-controls.json"),columns=14)

if __name__=="__main__":
    header=compile_checked()
    result=physical_check();seconds=result.pop("seconds")
    result["normal"]=normal_check()
    result.update(header=header,binary=sha(ROOT/"binary64-wide-column-flow"),builder=sha(Path(__file__)),
                  extended_control=sha(ROOT/"directed-column-controls.json"),arithmetic_test=sha(ROOT/"directed_arithmetic_check.cpp"),rectangles=4000)
    dst=ROOT/"binary64-wide-column-controls.json";tmp=dst.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(result,indent=2));tmp.replace(dst)
    print("binary64 physical closing matrix",seconds,"seconds, error",result["point_error"],flush=True)
