"""Spatial flow confinement on the full v2 range. Default replay is read-only."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
import range_frames as frames
import range_energy as core
import range_section as section
import range_rotation as rotation
import range_body as body

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
ORBIT=ROOT/'trappist-full-orbit'
OLD=ROOT/'trappist-spatial-cell'
NOM=ROOT/'trappist-spatial-returns'
FULL='b24ffcde6bfff2e3e9c1994adcf59cc3e11c67b3d0dc47a8dce32a9c42102a5d'
SEED='4cf0359fb9853fab6e930dfdf9dcb19e062459e3b63efdf3d8719f66c893c9d6'
CLAIMS={1000:('1.26e-12','1.32e-7','1.30e-7'),1000000:('1.03e-12','9.25e-8','9.1e-8')}

def read(name):
    return json.loads((HERE/name).read_bytes())

def sources():
    previous=frames.read(OLD/'cell.json',SEED)
    assert F(previous['results']['1000000']['free_start'])==F('2.7657e-16')
    assert previous['results']['1000000']['degree']==11
    src=['range_frames.py','range_section.py','range_field.py','range_energy.py',
         'range_body.py','range_rotation.py','replay.py','frames.json',
         'planar-basis.json','normal-basis.json','../trappist-spatial-cell/cell.json']
    for p,h in previous['sources'].items():
        if p.startswith('../'):
            assert sha256((HERE/p).read_bytes()).hexdigest()==h,p
            src.append(p)
    assert core.modified.__file__ and Path(core.modified.__file__).resolve()==NOM/'modified.py'
    assert section.FULL_SHA==FULL
    return {p:sha256((HERE/p).read_bytes()).hexdigest() for p in src}

def replay(full=False):
    src=sources()
    v2=frames.read(ORBIT/'full-range-certificate.json',FULL)
    coverage=section.coverage(v2,range(8))
    fr=read('frames.json')
    if full:
        subprocess.run([sys.executable,'-B','audit_family_record.py','--require-full'],cwd=ORBIT,check=True)
        if frames.certify()!=fr:raise ValueError("Moving frame and angle record mismatch")
        print("Physical transfers, direct spectral chords and frames reproduced",flush=True)
    hi=frames.ANGLE
    for rec in fr.values():
        spec=rec['spectrum']
        assert len(spec['chords']) in (8,32,128) and max(map(F,spec['chords']))==F(spec['chord'])
        assert frames.a(spec['chord'])<2*(frames.a(hi)/2).sin()
    g,h,d,motion=core.prepare(fr,hi)
    gains=body.comparison(d,motion)
    data=core.unpack(gains)
    trials={}
    for mode,start,outer in [('global','2.8e-16','2.93e-11'),('body','2.60e-13','2.46e-8')]:
        rows,lim=core.disks(g,h,d,data,mode)
        form,en=core.energy(g,h,rows)
        test=core.comparison_result(g,en,F(start),F(outer))
        # Separate lower bounds are for comparison, not extrapolations.
        trials[mode]=dict(rows=rows,limit=lim,comparison=test)
        print(mode,"million-return radius",start,"ratio",float(test['check']),flush=True)
    records,en=rotation.improved(g,d,fr,trials['body']['rows'])
    tests={}
    for n,(start,outer,bound) in CLAIMS.items():
        control=next(t for t in records['rows'] if t['radius']>=F(outer))
        p=core.continuous(g,h,en,n,control,F(start),F(outer))
        p['claimed_continuous']=F(bound)
        assert p['continuous']<=F(bound)<h['pad']
        print(n,"validated input",start,{k:float(p[k]) for k in
             ('start','outer','event','image_lift','endpoint','outgoing','distortion','fixed','extension',
              'orbit','alignment_cost','continuous','free_outer','lifted_outer','check')},flush=True)
        tests[str(n)]=p
    return dict(sources=src,coverage=coverage,geometry=g,field=h,form=form,
                body=gains,methods=trials,rotation=records,
                energy=dict(degree=en.degree,radius=en.radius,f=en.f,z=en.z,p=en.p,tau=en.tau),
                results=tests)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='Replay v2 and reconstruct interval frame certificates')
    parser.add_argument('--record',action='store_true',help='Regenerate downstream range.json for development')
    args=parser.parse_args()
    path=HERE/'range.json'
    data=(json.dumps(replay(args.full),default=str,sort_keys=True,indent=2)+'\n').encode()
    if args.record:path.write_bytes(data)
    if path.read_bytes()!=data:raise ValueError("Range certificate mismatch")
    print("All eight cells and seven joins verified",sha256(data).hexdigest())

