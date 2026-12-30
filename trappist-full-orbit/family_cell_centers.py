"""Measure physical variational errors at the reusable central node of each analytic cell."""
from family_columns import column_folder,sweep,nodes_for
from family_column_bound import cardinal_values
from node_inverse import *
from functools import lru_cache
import os

@lru_cache(maxsize=2)
def models_for(mode):
    folder="node-models" if mode=="planar" else "normal-models"
    paths=[ROOT/folder/f"{j:02}.json" for j in range(13)]
    return list(map(sha,paths)),list(map(read,paths))

def measure_center(k,b,h,mode,order,steps,mixed=False):
    radius="1e-16"
    path=column_folder(k,13,mode,radius,order,steps,b,h,mixed)/"006.json"
    report=path.parent/"center-error.json"
    pins,models=models_for(mode)
    if path.exists() and report.exists():
        saved=read(report)
        if saved["point"]==sha(path) and saved["models"]==pins:return A(saved["point_error"])
    compact=mode=="normal"
    sweep(k,13,6,7,mode,radius,order,steps,str(b),str(h),compact=compact,directed=not (compact or mixed),mixed=mixed)
    rec=read(path)
    assert rec["normalized_mass"]==str(b) and rec["polynomial"]==sha(ROOT/"family-polynomial.json")
    meas=M([list(map(A,col)) for col in rec["columns"]]).transpose()
    model=M(meas.nrows(),meas.ncols())
    for w,d in zip(cardinal_values(b,nodes_for(13)),models):
        if w.is_zero():continue
        rows=[list(map(a,row)) for row in d["matrix"][k]]
        if not compact:
            for i,row in enumerate(rows):row.extend([a(d["time"][k][i]),a(d["angle"][i]) if k==71 else A(0)])
        model+=M(rows)*w
    e=norm(meas-model)
    tmp=report.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(dict(point=sha(path),models=pins,panel=k,mode=mode,
                                  normalized_mass=str(b),point_error=box(e)),indent=1))
    tmp.replace(report)
    return e

def run(first,stop):
    ctx.prec=256;assert 0<=first<stop<=72
    for mode,order,steps in (("planar",16,40),("normal",14,32)):
        for k in range(first,stop):
            cover=read(ROOT/"domain-cover"/f"{k:02}.json")
            wider=ROOT/"derivative-cover"/f"{k:02}.json"
            cells=read(wider)["cells"] if wider.exists() else cover["cells"]
            for cell in cells:
                b,h=F(cell["center"]),F(cell["halfwidth"])
                e=measure_center(k,b,h,mode,order,steps)
                print("physical error at reusable cell midpoint",k,mode,b,float(e),flush=True)

if __name__=="__main__":run(int(sys.argv[1]),int(sys.argv[2]))
