"""Two nonlinear comparisons on the full planet-d interval."""
from fractions import Fraction as F
from types import SimpleNamespace
from pathlib import Path
import sys

import range_frames as frames
import range_field as field
import range_section as section
from range_frames import a,cap,SCALE,ORBIT,HERE,ctx
NOM=HERE.parent/'trappist-spatial-returns'
sys.path.insert(0,str(NOM))
import modified
if not __debug__:raise RuntimeError("Enable proof assertions")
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

def global_disk(g,h,r):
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


def prepare(fr,hi):
    assert 0<hi<=frames.ANGLE
    blocks=[fr[key] for key in ("planar","normal")]
    for block in blocks:
        for k in ('metric_defect','frame_defect','segment_inverse_defect'):
            assert 0<=F(block[k])<1
    g={k:max(F(d[k]) for d in blocks) for k in
       ('embed','extract','segment','prefix','suffix','inverse_angle')}
    g.update({k:F(fr['planar'][k]) for k in ('event_linear','event_suffix')})
    g.update(section.certify())
    lo=down(1/g['inverse_angle'],10**10)
    assert 0<lo<hi
    modified.homological=SimpleNamespace(bounds=lambda:dict(angle_hi=hi,angle_lo=lo),rational=a)
    modified._inverse_bounds.cache_clear()
    aa,bb,inverse=modified._inverse_bounds()
    assert (aa,bb)==(hi,lo) and 12*hi<F('6.28')
    h=field.certify()
    with ctx.workprec(160):
        l=a(h['log'])
        g['growth']=cap((l*a('1.05')).exp())
        g['weight']=cap(144*((3*l*a('1.05')).exp()-1)/(3*l))
    g.update(angle_lo=lo,angle_hi=hi,average_inverses=inverse[2:11])
    def merged(key):
        return [max(F(u),F(v)) for u,v in zip(*(b[key] for b in blocks),strict=True)]
    segments=[[[F(x) for x in row] for row in b['segments']] for b in blocks]
    seg=[[max(v) for v in zip(*p,strict=True)] for p in zip(*segments,strict=True)]
    assert len(seg)==73 and all(len(row)==k+1 and row[k]==1 for k,row in enumerate(seg))
    d=dict(segments=seg,field=h,prefix=merged('prefixes'),suffix=merged('suffixes'),
           event_suffix=list(map(F,fr['planar']['event_suffixes'])))
    motion={k:fr[k]['rotations'] for k in fr}
    return g,h,d,motion

def unpack(body):
    return [[list(map(F,p)) for p in row] for row in body['rows']],list(map(F,body['linear']))

def poly(p,x):
    return p[0]+x*(p[1]+p[2]*x)

def body_disk(g,d,terms,r):
    h=d['field']
    v,D=lift(g,h,r)
    raw_force=[]
    projected=F(0)
    C=[]
    body,linear=terms
    assert len(body)==len(linear)==73
    for j,(row,coeff) in enumerate(zip(d["segments"],body,strict=True)):
        b,y=coeff
        previous=up(row[0]*D+sum(gain*f for gain,f in zip(row[:-1],raw_force,strict=True)))
        gap=1-b[1]*r
        if gap<=0:raise ValueError("nonlinear displacement linear comparison")
        c=supersolution((previous+b[0])/gap,b[2]*r*r/gap)
        assert c>previous+poly(b,r*c)
        C.append(c)
        raw_force.append(poly(b,r*c))
        projected+=poly(y,r*c)
    pointwise=[up(u+g["growth"]*r*c) for u,c in zip(linear,C)]
    tube=max(pointwise)
    if tube*r>=h["pad"]:raise ValueError("complex displacement domain")
    before=up(d["prefix"][-1]+r*C[-1])
    event=up(d["event_suffix"][0]*D+sum(w*b for w,b in zip(d["event_suffix"],raw_force,strict=True)))
    H=h["event2_blocks"]
    cross=field.norm(H[0][1:])
    def short(w):
        return H[0][0]*before**2/2+cross*before*w+h["event2"]*w*w/2
    w=g["event_linear"]+r*event
    for _ in range(40):
        w=up(g["event_linear"]+r*(event+g["event"]*short(w)))+F(1,10**18)
        if w>g["event_linear"]+r*(event+g["event"]*short(w)):break
    else:raise ValueError("signed event inclusion")
    ratio=g["event"]*h["event2"]*r*field.norm((before,w))
    endpoint=up(before+r*short(w))
    if field.norm((before,w))*r>=h["event_domain"] or ratio>=1 or endpoint*r>=h["pad"]:
        raise ValueError("section re-entry")
    lift_term=up(d["suffix"][0]*D)
    event_term=up(g["extract"]*short(w))
    return dict(radius=r,beta=up(lift_term+projected+event_term),lift=v,tube=tube,
                linear_plus_error=before,event=w,event_contraction=up(ratio),endpoint=endpoint,
                lift_beta=lift_term,integral_beta=up(projected),event_beta=event_term,
                correction=C,pointwise=pointwise)


def disks(g,h,d,body,mode):
    out=[]
    for r in (F(m,10**k) for k in range(13,5,-1) for m in (1,2,4,6,8)):
        try:
            if mode=='global':
                out.append(global_disk(g,h,r))
            else:
                out.append(body_disk(g,d,body,r))
        except ValueError as exc:
            if not out:raise
            return out,dict(radius=r,obstruction=str(exc))
    return out,None

def energy(g,h,disks,extra=None):
    f=form(g,h,F('4e-6'))
    R=disks[-1]['radius']
    assert R<=f['form_radius']
    en=modified.energy(disks[-1]['beta'],R,f['form_variation'],degree=11,
                       disks=[(d['radius'],d['beta']) for d in disks[:-1]],
                       form_radius=f['form_radius'],**(extra or {}))
    return f,en

def propose(g,model,n):
    trial=model.optimize(n,max_outer=model.radius/3)
    print(n,'free trial',float(trial['start']/g['extract']),'outer',float(trial['outer']),flush=True)
    return trial

if __name__=='__main__':
    import json,range_body
    fr=json.loads((HERE/'frames.json').read_bytes())
    print("Conditional estimates using angle",float(frames.ANGLE))
    g,h,d,motion=prepare(fr,frames.ANGLE)
    comparison=range_body.comparison(d,motion)
    for mode in ('global','body'):
        rows,limit=disks(g,h,d,unpack(comparison),mode)
        f,en=energy(g,h,rows)
        print(mode,len(rows),'trial disks, final',float(en.radius),'first beta',float(rows[0]['beta']),'last',float(rows[-1]['beta']),limit)
        propose(g,en,1000000)


def continuous(g,h,en,n,control,start,outer):
    """Validate even the would-be exit step, plus the longer of the two flight branches."""
    p=en.evaluate(start*g['extract'],outer,n)
    assert p['check']<1 and p['distortion']<1 and 0<outer<=control['radius']
    end=p['outgoing']
    assert end<en.radius
    lv,_=lift(g,h,end)
    assert lv*end<h['pad'] and control['endpoint']*outer<h['pad']
    # For elapsed time past the nominal period compare both unrotated
    # trajectories for the same extra time, before any endpoint adjustment.
    w=control['event']*outer
    z=control['linear_plus_error']*outer
    assert 0<w<h['event_domain'] and h['log']*w<1
    extension=up(z/(1-h['log']*w))
    fixed=up(outer*control['tube'])
    assert max(extension,fixed)<h['pad']
    # Interpolate the time and axial gauge continuously during each flight.
    align=up(field.norm((h['size'],h['state']))*w)
    free=up(g['embed']*outer)
    orbit=up(max(extension,fixed))
    p.update(free_start=start,free_outer=free,lifted_outer=up(control['lift']*outer),
             disk=control['radius'],event=up(w),fixed=fixed,extension=extension,
             alignment_cost=align,continuous=orbit+align,orbit=orbit,
             endpoint=up(control['endpoint']*outer),image_lift=up(lv*end))
    assert p['continuous']<h['pad'] and len(control['pointwise'])==73
    return p

def comparison_result(g,en,start,outer):
    r=en.evaluate(g['extract']*start,outer,10**6)
    assert r['check']<1 and r['outgoing']<en.radius
    return dict(free_start=start,outer=outer,check=r['check'],outgoing=r['outgoing'])

