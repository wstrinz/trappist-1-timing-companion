"""Enclose the action of the closing seam and the fixed levels on the full shooting vector."""
from family_forcing import *
import os

def run(N,first,stop):
    ctx.prec=320;assert 0<=first<stop<=N+1
    ellipse=ROOT/"family-inverse-p36-ellipse-2_1.json";doc=read(ellipse)
    assert doc["certified"] and doc["ellipse_ratio"]=="2"
    dest=ROOT/"closing-green"/str(N);dest.mkdir(parents=True,exist_ok=True)
    solver=ShootingSolve(doc["samples"]);pin=sha(ellipse)
    for i in range(first,stop):
        f=dest/f"{i:03}.json"
        if f.exists():assert read(f)["ellipse"]==pin;continue
        c,l=solver.closing_weights((A.pi()*i/N).cos());assert min(c,l)>0
        tmp=f.with_suffix(".tmp");tmp.write_text(json.dumps(dict(index=i,N=N,ellipse=pin,close=box(c),level=box(l))));tmp.replace(f)
    files=[dest/f"{i:03}.json" for i in range(N+1)]
    if not all(f.exists() for f in files):return
    vals=[]
    for i,f in enumerate(files):
        z=read(f);assert (z["index"],z["N"],z["ellipse"])==(i,N,pin)
        vals.append([A(z["close"]),A(z["level"])])
    L=interpolation_norm(N);tail=(2*A(doc["shooting_inverse_norm"])/A(2)**N).upper()
    c,l=[(L*(max(col)+tail)+tail).upper() for col in zip(*vals)]
    out=dict(N=N,ellipse=pin,samples=list(map(sha,files)),close=box(c),level=box(l),
             interpolation_norm=box(L),tail=box(tail),scope="Uniform real model inverse restricted to panel 71 or to the two level rows")
    path=ROOT/"closing-green.json";tmp=path.with_suffix(f".{os.getpid()}.tmp");tmp.write_text(json.dumps(out,indent=2));tmp.replace(path)
    print("full-range closing and level inverse norms",float(c),float(l),flush=True)

if __name__=="__main__":run(*map(int,sys.argv[1:4]))
