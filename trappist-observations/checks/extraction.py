"""Replay both frozen reductions on all 14 visits. Never replace measured labels."""
import sys,math,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'photometry'))
from lock import check,sha
import reduce

def run(test,diagnose=False,registered=False):
    check()
    target=ROOT/('results/photometry.json' if test else 'checks/calibration-mac.json')
    if test:assert sha(target)=='aa953b5eef75fda36b27781fc2175ac70959ded3d50aeaf0655832bec472ec99'
    actual=reduce.series(test)
    prior=json.loads(target.read_bytes())
    if diagnose:
        tagfile=ROOT/'scratch'/('test-comparison.json' if test else 'control-comparison.json')
        tagfile.parent.mkdir(exist_ok=True)
        tagfile.write_bytes((json.dumps(actual,default=lambda x:x.tolist(),sort_keys=True,allow_nan=False,indent=1)+'\n').encode())
        print('Separate diagnostic measurements',tagfile.name,sha(tagfile))
        return
    if registered and test and sys.platform=='win32':
        win=ROOT/'checks/measurement-win.json'
        assert sha(win)=='e904282475e5e637e9e185341c0fafefb3be4a110be81ff6eeea453a949dde8f'
        print('Checking the complete Windows rerun separately. Primary scores still use the Apple file.')
        prior=json.loads(win.read_bytes())
    assert set(actual)==set(prior) and len(actual)==(11 if test else 3)
    maximum=0
    streams=0
    for tag,rows in actual.items():
        assert set(rows)==set(prior[tag])=={'primary','alternate'}
        for reduction,x in rows.items():
            b=prior[tag][reduction]
            for k in ('first','missing','bins'):assert b[k]==x[k]
            assert x['events'].keys()==b['events'].keys()
            for p,event in x['events'].items():
                old=b['events'][p]
                assert event['flags']==old['flags'] and event['epoch']==old['epoch']
                err=86400*abs(event['mid']-old['mid'])
                assert math.isfinite(err)
                maximum=max(maximum,err)
                streams+=1
                if err>.025:print('Check platform difference',tag,p,reduction,err,flush=True)
                assert err<.25,(tag,p,reduction,err)
    print('Replayed',streams,'measurements. Largest platform difference in seconds',maximum,flush=True)
if __name__=='__main__':
    which=[w for w in sys.argv[1:] if w not in ('--diagnose','--registered')]
    assert len(which)<=1 and all(w in ('controls','test') for w in which)
    for name in ('controls','test'):
        if not which or name in which:run(name=='test','--diagnose' in sys.argv,'--registered' in sys.argv)

