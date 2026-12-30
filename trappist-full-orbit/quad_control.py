"""Measure numerical proposal error against independent outward endpoint tapes."""
from endpoint import *
from time import monotonic
def run():
    xx,mm,period,angle=trial(delta);zero=[A(0)]*28;previous={};out=[]
    for n in (6,8,12,16):
        native=Probe(n,"probe-quad",40);tic=monotonic();gap=A(0);change=A(0)
        for k in (0,23,71):
            y,_=native(k,xx[k],mm,period,zero)
            if k==71:y=rot(y,angle.cos(),angle.sin())
            tape=read(ROOT/"endpoint-tapes"/f"{k:02}-+1.json")
            gap=max(gap,max((v-A(w)).abs_upper() for v,w in zip(y,tape["endpoint"])))
            if k in previous:change=max(change,max((v-w).abs_upper() for v,w in zip(y,previous[k])))
            previous[k]=y
        native.close()
        out.append(dict(steps=n,seconds_per_panel=(monotonic()-tic)/3,distance_upper=box(gap),change=box(change)))
        print(n,out[-1]["seconds_per_panel"],float(gap),float(change),flush=True)
    (ROOT/"quad-control.json").write_text(json.dumps(out,indent=2))
if __name__=="__main__":run()
