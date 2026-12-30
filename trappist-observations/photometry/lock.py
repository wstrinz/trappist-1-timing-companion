"""Local, read-only after creation. Verify both information barriers before reduction."""
import hashlib,json
from pathlib import Path
from datetime import datetime,timezone
import sys
B=Path(__file__).resolve().parent.parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def sources():
    reads=['DESIGN.md','FORECAST.md','common.py','score.py','refs/overlaps.json','refs/public-curves.json',
           'refs/elements_noprior_students.txt','refs/index.py','refs/reserve.py']
    data=[*sorted((B/'inputs').glob("*.json")),*sorted((B/'forecasts').glob("*.json"))]
    code=[p for p in sorted((B/'fit').iterdir()) if p.suffix in ('.py','.json','.cpp')]
    return sorted([B/v for v in reads]+data+code)
def reduction():
    return [B/t for t in ['photometry/reduce.py','photometry/lock.py','checks/calibration-mac.json','refs/public-curves.json',
                           'refs/sealed-southworth.json','inputs/index.json','inputs/spitzer.json','inputs/legacy-jwst.json']]
def makepaths(paths):
    return {p.relative_to(B).as_posix():sha(p) for p in paths}
def verify_photons():
    # Verify the archived bytes without parsing the flux column.
    l=json.loads((B/'refs/public-curves.json').read_bytes())
    assert len(l)==14
    for x in l:
        p=B/'refs/public'/x['key'].split('/')[-1]
        assert sha(p)==x['sha256'] and p.stat().st_size==x['length']
    assert sha(B/'refs/sealed-southworth.json')=='01c0ebe40d42012ac5eb761fe2518a043e1ec069b95ef012672b661f5bbdffa5'
def validate_roster():
    roster=json.loads((B/'inputs/labels.json').read_bytes())
    assert len(roster)==225 and sum(q[0]=='prime' for q in roster)==22 and sum(q[0]=='ground' for q in roster)==8
    names='forward reverse linear rate5 rate6 single relaxed orbits14 orbits18 jacobi ray-fixed ray-vary agol agol-light'.split()
    assert {p.stem for p in (B/'forecasts').glob('*.json')}==set(names)
    for name in names:
        d=json.loads((B/'forecasts'/(name+'.json')).read_bytes())
        assert d['model']==name and [r[:3] for r in d['dates']]==roster
        assert all(isinstance(q[-1],float) and 7300<q[-1]<11300 for q in d['dates'])
def check(create=False):
    if not __debug__:raise RuntimeError('Use normal Python')
    verify_photons()
    validate_roster()
    for stage,files in [('dynamics',sources()),('timing',reduction())]:
        output=B/(stage+'.lock.json')
        if create:
            assert not output.exists()
            assert not (B/'results/photometry.json').exists()
            d=dict(utc=datetime.now(timezone.utc).isoformat(),hashes=makepaths(files))
            with output.open('xb') as file:file.write((json.dumps(d,sort_keys=True,indent=1)+'\n').encode())
        old=json.loads(output.read_bytes())
        if old['hashes']!=makepaths(files):raise ValueError('Change since freeze '+stage)
        print(stage,old['utc'],sha(output),flush=True)
if __name__=='__main__':check('--create' in sys.argv)
