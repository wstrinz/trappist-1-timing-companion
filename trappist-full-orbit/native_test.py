"""Independent Taylor fixture, C0 endpoint controls and E36 C1 tape controls."""
from native_flow import *
from nominal_inverse import SCRATCH,iv
from tempfile import TemporaryDirectory
from time import process_time,monotonic

def test():
    ctx.prec=256
    with TemporaryDirectory() as folder:
        path=Path(folder)/"fixture.graph"
        path.write_text("1 6\nx 0\nx 1\nx 2\ns 0\ni 3\n* 1 4\n5\n")
        flow=NativeFlow(path,224,18,32,1)
        y,d=flow([A(1),a("1/4"),A(1)],[A(1),a("1/2"),A(0)])
        result=a("11/8")**a("2/3")
        assert y[0].contains(result) and d[0].contains(a("3/2")/result.sqrt())
        flow.close()
        flow=NativeFlow(path,224,18,32,3)
        blocks=[[A(1),A(1),A(0),A(0)],[a("1/4"),a("1/2"),A(0),A(0)],[A(1),A(0),A(0),A(0)]]
        jet=flow.jet(blocks)[0]
        ctx.cap=4
        analytic=(((S(blocks[0]).sqrt()**3+a("3/2")*S(blocks[1])).log())*a("2/3")).exp()
        assert all(y.contains(analytic[j]) for j,y in enumerate(jet))
        flow.close()
    graph=ROOT/"adm-2.graph";sign=1
    xx,mm,t,angle=trial(delta*sign)
    flow=NativeFlow(graph,224,18,64,0);tic=monotonic()
    y=flow(xx[71]+[mm[3],t]);y=rot(nominal_rot(y),angle.cos(),angle.sin())
    ref=read(ROOT/"endpoint-tapes/71-+1.json")
    assert all(v.overlaps(A(w)) for v,w in zip(y,ref["endpoint"]))
    print("28 independent endpoint rows",monotonic()-tic,flush=True);flow.close()
    flow=NativeFlow(graph,224,18,64,1);tic=monotonic()
    for k,j in [(0,2),(71,17)]:
        y,d=flow(X[k]+[m[3],T],[A(int(i==j)) for i in range(28)]+[A(0),A(0)])
        if k==71:y,d=nominal_rot(y),nominal_rot(d)
        path=SCRATCH/"orbit-e36-day-20261127"/"cols"/f"{k:02}-{j:02}.json"
        assert sha(path)==dict(score["per_panel"][k]["cols"])[j]
        tape=read(path)
        assert all(v.overlaps(iv(w)) for v,w in zip(d,tape["derivative"]))
        assert all(v.overlaps(iv(w)) for v,w in zip(y,tape["state"]))
    print("56 E36 derivative rows",monotonic()-tic,flush=True);flow.close()
    (ROOT/"native-controls.json").write_text(json.dumps(dict(graph=sha(graph),source=sha(ROOT/"interval_flow.cpp"),
                kernel=sha(OLD/"pilot31.py"),control=sha(ROOT/"native_test.py"),endpoint=sha(ROOT/"endpoint-tapes/71-+1.json"),
                fixture="x'=m/sqrt(x), state and joint slope",regional_controls=[[0,2],[71,17]]),indent=2))
if __name__=="__main__":test()
