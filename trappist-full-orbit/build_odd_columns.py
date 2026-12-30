"""Build the 224-state interval solver and compare its variational graph with the spatial dual engine."""
from native_flow import *
from tempfile import TemporaryDirectory
import os
from odd_graph import build

def run():
    source=ROOT/"interval_flow.cpp";ctrl=read(ROOT/"native-controls.json")
    assert sha(source)==ctrl["source"]
    txt=source.read_text();assert txt.count("n>42")==1
    prefix=Path(os.environ.get("FLINT_PREFIX",Path.home()/"local"))
    graph=build()
    with TemporaryDirectory() as d:
        src=Path(d)/"wide.cpp";src.write_text(txt.replace("n>42","n>224"))
        subprocess.run(["g++","-std=c++17","-O3","-I"+str(prefix/"include"),str(src),"-L"+str(prefix/"lib"),
                        "-Wl,-rpath,"+str(prefix/"lib"),"-lflint","-lmpfr","-lgmp","-o",str(ROOT/"odd-column-flow")],check=True)
    x=X[71];basis=[A(int(j==i)) for j in range(14) for i in range(14)]
    wide=NativeFlow(graph,160,14,24,0,"odd-column-flow");y=wide(x+basis+[m[3],T]);wide.close()
    spatial=[v for i in range(0,28,2) for v in (x[i],x[i+1],A(0))]+[m[3],T]
    directions=[[int(i==j) for i in range(14)] for j in (0,7,13)]+[[i%5-2 for i in range(14)]]
    dual=NativeFlow(ROOT/"adm-3.graph",160,14,24,len(directions),"column-flow")
    z=dual.jet([[v]+[A(w[i//3]) if i<42 and i%3==2 else A(0) for w in directions] for i,v in enumerate(spatial)])
    dual.close()
    for i,row in enumerate(z):
        if i%3!=2:
            assert row[0].overlaps(y[2*(i//3)+i%3]) and all(v.contains(0) for v in row[1:])
        else:
            assert row[0].contains(0)
            for j,w in enumerate(directions):
                val=sum(y[28+14*k+i//3]*s for k,s in enumerate(w));assert val.overlaps(row[j+1])
    dst=ROOT/"odd-graph-controls.json"
    dst.write_text(json.dumps(dict(source=sha(source),builder=sha(ROOT/"build_odd_columns.py"),generator=sha(ROOT/"odd_graph.py"),
             binary=sha(ROOT/"odd-column-flow"),graph=sha(graph),independent=sha(ROOT/"column-controls.json"),
             comparison_directions=directions,panel=71,order=14,steps=24),indent=2))
    print("normal matrix graph matched three columns, a mixed direction and all planar rows",flush=True)

if __name__=="__main__":run()
