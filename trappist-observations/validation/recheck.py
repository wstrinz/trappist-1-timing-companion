"""Substitute a freshly integrated pair for the signed event certificates.

Meridian predictors are compared with much tighter tolerances than those
used by the clock proofs. Always supply the original verified initial file
and exact solver arguments when regenerating the streams.
"""
from variation import *
from exclude import ceil
import argparse

def predictors(path):
    h,tail,events=read_stream(path)
    result={}
    for row in path.read_text().splitlines():
        if not row.startswith('R '):continue
        _,i,j,k,r,*v=row.split()
        key=int(i),int(j)
        assert key not in result and len(v)==14
        result[key]=(h*(int(k)+F(r)),list(map(F,v)))
    assert len(result)==len(events)
    return h,h*tail[0],result

def compare(reference,src):
    h1,time,old=predictors(reference)
    h2,span,new=predictors(src)
    assert old.keys()==new.keys() and time==span
    clock=max(abs(old[k][0]-new[k][0]) for k in old)
    state=max(abs(x-y) for k in old for x,y in zip(old[k][1],new[k][1],strict=True))
    # Each new numerical proposal has an exact dyadic evaluation time
    # and <1e-13 Arb radius, with 17-digit printing of values below 6.
    assert clock+F('1e-15')<F('1e-13')
    assert state+F('1e-13')+F('1e-14')<F('1e-11')
    assert F('9e-12')+F('1e-13')+F('1e-14')<F('1e-11')
    return dict(n=len(old),reference_step=h1,new_step=h2,span=span,clock=clock,coordinates=state,
                reference=sha256(reference.read_bytes()).hexdigest(),stream=sha256(src.read_bytes()).hexdigest())

def check(name,paths,prior=None):
    x,u,r,files,slopes=raw_info(name)
    assert len(x)==42 and u>0 and set(files)==set(paths)=={'back','forward'}
    caps(x)
    fixed=BASE/'results'/('variation-'+name+'.json')
    v=json.loads(fixed.read_bytes())['certified']['1']
    assert F(v['raw'])==r
    if name in SUBJECT:
        a0,origin,unit=input42(False,name)
        assert x==a0 and u==unit
    else:
        data=json.loads((BASE/'results'/('profile.json' if name=='profile' else name+'-input.json')).read_bytes())
        origin=F(data['t0'])
        assert F(data['unit'])==u
    initial=HERE/(SOURCE[name]+'.txt') if name in SUBJECT else BASE/name/'state.txt'
    assert list(map(F,initial.read_text().split()))==x
    records={};chunks={}
    for sign,src in paths.items():
        ref,digest=files[sign]
        assert digest==sha256(ref.read_bytes()).hexdigest()
        pred=compare(ref,src)
        assert pred['span']==(-2400 if sign=='back' else 13600 if name in SUBJECT else 10000)
        h,simple,b=prepare(src)
        proof,dates=chronology(src,x,origin,u)
        assert simple['steps']==proof['steps'] and pred['stream']==proof['sha256']
        # Regenerated nominal transfer, then the enhanced-radius induction.
        ri=feasible(h,simple,b) if prior is None else F(prior['arcs'][sign]['admissible'])
        a0=carry(b,h,ri,True)
        if not a0 or ri<r:
            raise ValueError(('insufficient regenerated radius',sign,str(ri),str(r)))
        assert a0['continuous']<F('2e-10')
        chunks[sign]=(b,h)
        records[sign]=dict(meridians=pred,admissible=ri,carry=a0,transfer=proof)
        print(sign,'admissible radius',float(ri),'meridians',pred['n'],
              'clock delta',float(pred['clock']),'coordinate delta',float(pred['coordinates']),flush=True)
    ri=min(z['admissible'] for z in records.values())
    assert r<=ri<F('1e-10')
    variations={}
    for label,radius in [('archive',r),('regenerated',ri)]:
        steps={side:stretch(b,h,radius) for side,(b,h) in chunks.items()}
        M=max(j['continuous'] for j in steps.values())
        variations[label]=dict(raw=radius,arcs=steps,flow_bound=M,
              relative_rate=ceil(F(M,v['flow_jacobian']),10**14),
              relative_displacement=ceil(F(M,v['flow_jacobian'])*radius/r,10**14))
        print(label,'common radius',float(radius),'true Jacobian norm upper',M,flush=True)
    result=dict(name=name,initial=sha256(initial.read_bytes()).hexdigest(),
         reference_flow=sha256(fixed.read_bytes()).hexdigest(),arcs=records,old_radius=r,
         radius=ri,variation=variations,improvement=ri/r)
    if name=='joint' and all((p.with_suffix(p.suffix+'.xy')).is_file() for p in paths.values()):
        result['xy']={k:sha256(p.with_suffix(p.suffix+'.xy').read_bytes()).hexdigest()
                      for k,p in paths.items()}
    return result

def pilot():
    ref=HERE/'ray-1280.txt';src=HERE/'q-initial-640.txt'
    a=compare(ref,src)
    assert a['n']==67 and a['span']==160
    assert a['reference_step']==F(1,8) and a['new_step']==F(1,4)
    # Inject an error into one of the twelve auxiliary coordinates.
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as d:
        path=Path(d)/'bad.txt'
        lines=src.read_text().splitlines()
        k=next(i for i,s in enumerate(lines) if s.startswith('R '))
        vals=lines[k].split()
        vals[-2]=str(F(vals[-2])+F('1e-9'))
        lines[k]=' '.join(vals)
        path.write_text('\n'.join(lines)+'\n')
        predictors(path)
        try:compare(ref,path)
        except AssertionError:pass
        else:raise AssertionError('corrupted longitudinal prediction accepted')
    print('Different step and degree, all',a['n'],'meridian records agree. Auxiliary change rejected.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    ap=argparse.ArgumentParser()
    ap.add_argument('name',choices=['pilot',*SUBJECT,'profile','widths','joint'])
    ap.add_argument('--back',type=Path)
    ap.add_argument('--forward',type=Path)
    ap.add_argument('--record',action='store_true')
    options=ap.parse_args()
    name=options.name
    if name=='pilot':
        assert not (options.back or options.forward or options.record)
        pilot()
    elif options.back is not None or options.forward is not None:
        assert options.back and options.forward and not options.record
        check(name,dict(back=options.back,forward=options.forward))
    else:
        assert name=='joint'
        dest=BASE/'results/joint-mesh.json'
        assert options.record==(not dest.exists())
        paths={s:BASE/'joint'/('refined-'+s+'.txt') for s in ('back','forward')}
        for p in paths.values():assert p.read_text().splitlines()[0].startswith('S2 32 16 ')
        old=json.loads(dest.read_bytes()) if dest.exists() else None
        save_or_check(dest,check(name,paths,old),options.record)
