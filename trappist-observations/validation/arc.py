"""Verify one signed native stream, optionally from a second build.

This verifies a completed direction independently while the other direction is
running. It cannot substitute for the two-direction join and catalog coverage.
"""
from verify import *
from pathlib import Path

def replay(name,side,path,compare):
    ref=HERE/(name+'-v2-'+side+'.txt')
    path=path or ref
    x,origin,unit=input42(False,name)
    caps(x)
    expected=-2400 if side=='back' else 13600
    h,g,events=read_stream(path)
    assert h*g[0]==expected
    record=BASE/'results'/(name+'-ivp.json')
    saved=json.loads(record.read_bytes()) if record.is_file() else None
    if compare and not saved:raise ValueError('Comparison requires a verified pair of reference arcs')
    rad=F(saved['initial']) if saved else None
    q,times=chronology(path,x,origin,unit,rad)
    if saved:
        row=saved['chronology'][side]
        assert row['sha256']==sha256(ref.read_bytes()).hexdigest()
        assert row['brackets']==len(times) and row['events']==len(events)
        checked=0
        for key,r in saved['samples'].items():
            assert (key in times)==(F(r['t'])*h>0)
            if key in times:
                l,u=map(F,r['date'])
                c,d=map(F,times[key][1]['date'])
                assert c<=u and d>=l and max(u-l,d-c)*86400<F('.02')
                checked+=1
        assert checked>0
        print(checked,'dates overlap the saved proof.',
              'Stream byte identity',q['sha256']==row['sha256'])
    print('Single signed arc passed',name,side,'start',float(q['initial']))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('name',choices=SUBJECT)
    ap.add_argument('side',choices=('back','forward'))
    ap.add_argument('stream',type=Path,nargs='?')
    args=ap.parse_args()
    replay(args.name,args.side,args.stream,args.stream is not None)

