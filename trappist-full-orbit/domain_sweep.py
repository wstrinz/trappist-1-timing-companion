"""Prove complex neighborhoods covering the full real mass axis for every panel."""
from complex_recenter import *

def cover_panel(k):
    folder=ROOT/"domain-cover";folder.mkdir(exist_ok=True);dst=folder/f"{k:02}.json"
    polynomial=sha(ROOT/"family-polynomial.json");controls=sha(ROOT/"complex-controls.json")
    if dst.exists():
        old=read(dst);assert old["polynomial"]==polynomial and old["controls"]==controls
        assert all(sha(ROOT/"complex-domains"/row["file"])==row["sha"] for row in old["cells"])
        return
    cells=[];failures=[]
    def try_cell(b,h,depth):
        for ratio,d,chunks,steps in [(2,3,16,4),(2,4,24,3),(F(3,2),3,16,4)]:
            radius=h*ratio;eps=F("1e-6")
            tag="-".join(str(v).replace("/","_") for v in (k,b,radius,eps,d,chunks,steps))
            p=ROOT/"complex-domains"/f"centered-{tag}.json"
            if not p.exists():
                try:p=run(k,str(b),str(radius),str(eps),d,chunks,steps)
                except ArithmeticError as e:
                    failures.append([str(b),str(h),str(radius),d,str(e)])
                    continue
            z=read(p)
            assert (z["panel"],z["polynomial"],z["controls"],F(z["center"]),F(z["outer"]),F(z["unknown_perturbation"]))==(k,polynomial,controls,b,radius,eps)
            cells.append(dict(center=str(b),halfwidth=str(h),file=p.name,sha=sha(p)))
            return
        if depth>=3:raise ArithmeticError(f"unresolved analytic neighborhood for panel {k}, {b} +/- {h}")
        try_cell(b-h/2,h/2,depth+1);try_cell(b+h/2,h/2,depth+1)
    try_cell(F(0),F(1),0)
    edge=F(-1)
    for row in cells:
        b,h=F(row["center"]),F(row["halfwidth"]);assert b-h==edge;edge=b+h
    assert edge==1
    tmp=dst.with_suffix(".tmp");tmp.write_text(json.dumps(dict(panel=k,cells=cells,polynomial=polynomial,
        controls=controls,failed_trials=failures,normalized_interval=["-1","1"]),indent=2));tmp.replace(dst)
    print("full analytic cover",k,len(cells),flush=True)
if __name__=="__main__":
    for k in range(int(sys.argv[1]),int(sys.argv[2])):cover_panel(k)
