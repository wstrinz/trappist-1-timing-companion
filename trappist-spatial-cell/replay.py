"""Common finite-return radii on one closed planet-d mass cell. Never writes upstream."""
import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path
from types import SimpleNamespace

if not __debug__:
    raise RuntimeError("Enable Python assertions for this replay")

import frames
import section
import cell_field as field
import angle
from flint import ctx
from frames import a, cap, SCALE, ORBIT, HERE

NOM=HERE.parent/'trappist-spatial-returns'
sys.path.insert(0,str(NOM))
import modified

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def sources():
    local=['frames.py','section.py','cell_field.py','angle.py','replay.py','frames.json','angle.json',
           'planar-basis.json','normal-basis.json']
    old=['../trappist-spatial-returns/'+name for name in
         ('modified.py','homological.py','independent.py','certificate.json')]
    v2=['../trappist-full-orbit/'+name for name in
        ('full-range-certificate.json','audit_family_record.py','verify_record.py','family_power_bounds.py')]
    out={p:digest(HERE/p) for p in local+old+v2}
    assert Path(modified.__file__).resolve()==NOM/'modified.py'
    assert out[old[0]]=='096c5711a13a6be024b1e9c1d78bc43a760859d0fd6301c0ed7052038232b488'
    assert out[old[1]]==angle.HOMOLOGICAL and out[old[2]]==section.AUDIT_SHA
    assert out[old[3]]=='1c48e636dad91e208bc35baf5e85bff88d45e91cf621cf588ce7ebaa50b46917'
    assert out[v2[0]]==section.FULL_SHA==angle.FULL
    return out

def up(x,scale=10**24):
    assert x>=0
    return F(-(-x*scale//1),scale)

def down(x,scale):
    return F(x*scale//1,scale)

def supersolution(b,c):
    assert b>0 and c>0
    if 4*b*c>=1:
        raise ValueError("No strict scalar upper root")
    # b+c*z^2<z, with outward rounding followed by an exact inequality.
    z=up(b)
    for j in range(240):
        z=up(b+c*z*z)+F(1,10**20)
        if b+c*z*z<z and 2*c*z<1:
            return z
    raise ValueError("Could not enclose small root")

def lift(g,h,r):
    ell=g['level']*h['levels2']
    v=supersolution(g['embed'],r*ell/2)
    d=up(ell*v*v/2)
    assert g['embed']+r*d<v and r*v<h['pad'] and ell*h['pad']<1
    return v,d

def form(g,h,r):
    v,_=lift(g,h,r)
    c=g['level']*h['levels2']*r*v
    assert c<1
    delta=g['embed']*c/(1-c)
    return dict(form_radius=r,form_variation=up(SCALE*g['mass_max']*delta*(2*g['embed']+delta)),
                derivative_ratio=up(c),chart_image=up(v*r))

def disk(g,h,r):
    # Every time belongs to a nearest-knot half panel of length <=1.05.
    v,d=lift(g,h,r)
    b=h['second']*g['weight']/2
    seg=g['segment']
    z=supersolution(g['prefix']+r*seg*d,r*seg*b)
    force=up(d+b*z*z)
    assert z>g['prefix']+r*seg*force
    tube=up(g['growth']*z)
    if tube*r>=h['pad']:
        raise ValueError("trajectory domain")
    # Before short signed correction, the unprojected terminal knot is within z*r.
    event=g['event']
    k=event*h['event2']/2
    w=supersolution(g['event_linear']+r*(g['event_suffix']*force+k*z*z),r*k)
    joint=field.sqrt_hi(z*z+w*w)
    contraction=up(2*k*r*joint)
    if joint*r>=h['event_domain'] or contraction>=1:
        raise ValueError("signed event domain")
    short=up(h['event2']*(z*z+w*w)/2)
    endpoint=up(z+r*short)
    if r*endpoint>=h['pad']:
        raise ValueError("endpoint uniqueness domain")
    fixed=up(g['suffix']*force)
    return dict(radius=r,beta=up(fixed+g['extract']*short),lift=v,linear_plus_error=z,
                tube=tube,force=force,event=w,event_contraction=contraction,
                endpoint=endpoint,fixed_beta=fixed,short_beta=up(g['extract']*short))

def combined(d,angular):
    assert angular['source']==section.FULL_SHA and angular['normalized_interval']==['0','1/3']
    for b in ('planar','normal'):
        assert 0<F(angular[b]['neumann'])<1
        for k in ('metric_defect','frame_defect'):
            assert 0<=F(d[b][k])<1
    g={k:max(F(d[b][k]) for b in d) for k in
       ('embed','extract','segment','prefix','suffix','inverse_angle')}
    g.update({k:F(d['planar'][k]) for k in ('event_linear','event_suffix')})
    g.update(section.certify())
    hi=F(angular['angle_hi'])
    lo=down(1/g['inverse_angle'],10**10)
    assert 0<lo<hi==F('0.51')
    # Feed the uniform log bounds into the unchanged nominal energy code.
    # The replacement is scoped to this Python process, no upstream edits.
    modified.homological=SimpleNamespace(bounds=lambda:dict(angle_hi=hi,angle_lo=lo),rational=a)
    modified._inverse_bounds.cache_clear()
    aa,bb,inverse=modified._inverse_bounds()
    assert (aa,bb)==(hi,lo)
    h=field.certify()
    with ctx.workprec(160):
        l=a(h['log'])
        g['growth']=cap((l*a('1.05')).exp())
        g['weight']=cap(144*((3*l*a('1.05')).exp()-1)/(3*l))
    g.update(angle_lo=lo,angle_hi=hi,average_inverses=inverse[2:11])
    return g,h

def radii(g,h):
    # A geometric list of certified disks for one common Taylor germ.
    data=[]
    for r in (F(m,10**k) for k in range(14,6,-1) for m in (1,2,4,6,8)):
        try:
            data.append(disk(g,h,r))
        except ValueError:
            break
    assert len(data)>=2
    f=form(g,h,F('1e-6'))
    R=data[-1]['radius']
    assert R<=f['form_radius']
    en=modified.energy(data[-1]['beta'],R,f['form_variation'],degree=11,
                       disks=[(d['radius'],d['beta']) for d in data[:-1]],form_radius=f['form_radius'])
    return f,data,en

def result(g,h,disks,en,n):
    trial=en.optimize(n,max_outer=en.radius/3)
    outer=up(trial['outer'])
    # A little headroom and a short decimal initial radius in free coordinates.
    guess=trial['start']/g['extract']
    scale=10**4
    while scale*guess<10000:scale*=10
    start=down(guess*F(997,1000),scale)
    proof=en.evaluate(start*g['extract'],outer,n)
    assert proof['check']<1 and proof['distortion']<1
    end=proof['outgoing']
    assert end<en.radius
    d=next(row for row in disks if row['radius']>=outer)
    v,_=lift(g,h,end)
    assert v*end<h['pad'] and d['endpoint']*outer<h['pad']
    # No assumption that F maps r into itself in one step.
    proof.update(free_start=start,free_outer=up(g['embed']*outer),
                 lifted_outer=up(d['lift']*outer),event=up(d['event']*outer),
                 tube=up(d['tube']*outer),endpoint=up(d['endpoint']*outer),
                 image_lift=up(v*end),disk=d['radius'])
    print(n,{k:float(v) for k,v in proof.items() if k not in ('drift','energy_ratio')},flush=True)
    return proof

def verify(full):
    src=sources()
    d=json.loads((HERE/'frames.json').read_bytes())
    angular=json.loads((HERE/'angle.json').read_bytes())
    if full:
        subprocess.run([sys.executable,'-B','audit_family_record.py','--require-full'],cwd=ORBIT,check=True)
        assert angle.certify()==angular
        print("Whole-cell physical angle reproduced",flush=True)
        assert frames.certify()==d
        print("Whole-cell signed frames reproduced",flush=True)
    g,h=combined(d,angular)
    f,disks,en=radii(g,h)
    print("Uniform analytic radius",float(en.radius),"inverse angle",float(g['inverse_angle']),flush=True)
    results={str(n):result(g,h,disks,en,n) for n in (1000,1000000)}
    return dict(sources=src,normalized_cell=['0','1/3'],mass_base='0.000013073',mass_step='1e-8',
                geometry=g,field=h,form=f,disks=disks,energy=dict(f=en.f,z=en.z,p=en.p,tau=en.tau),
                results=results)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    data=verify(args.full)
    path=HERE/'cell.json'
    record=(json.dumps(data,default=str,sort_keys=True,indent=2)+'\n').encode()
    if args.write:
        path.write_bytes(record)
    else:
        assert json.loads(path.read_bytes())==json.loads(record)
    print("Cell record verified",digest(path),flush=True)

