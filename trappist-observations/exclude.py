"""Exact rational tests with arbitrary sightline, phase and integer origins on both branches."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from math import isqrt
import argparse,json
if not __debug__:raise RuntimeError("Use assertions")
HERE=Path(__file__).resolve().parent
P='bcdefgh'
DAY=86400
MAXTIME=F(37)
MINTIME=F(35)
PINS={'spitzer.json':'38c1bf9922a0437c2b3439035f9cdf06851b0d0818347cffd7a2b4f270fff71c',
      'legacy-jwst.json':'5a14833de7e92dff35372b8714c5e7328351630a1d15a33907fb29ead19e66a1',
      'global.json':'23258c98011886a99cf7faf440f74dc5720571a0140c394f1e515d6efc2326ab'}
def read(path):
    path=HERE/path
    b=path.read_bytes()
    if sha256(b).hexdigest()!=PINS[path.name]:raise ValueError('input changed '+path.name)
    return json.loads(b)
def normalize(rows):return [(P.index(p),int(n),F(t),F(e)) for p,n,t,e in rows]
def lower(x,s=1000000):return F(x*s//1,s)
def ceil(x,s=1000000):return -lower(-x,s)
def sqrt_lower(x,s=1000000):return F(isqrt(x*s*s//1),s)

def timescale(p,env,sample):
    # Eliminate time origin and sightline by same-planet differencing.
    g,G=map(F,p['gain'])
    low,high=map(F,p['residual'])
    assert 0<g<G and low<high
    wiggle=MAXTIME*((high-low+2*F(env['half_turns']))/g+2*F(env['delay_model'])/150)
    i,n,t,e=sample[0];_,m,T,E=sample[-1]; N=m-n
    assert N>0 and T>t+wiggle
    mid=sum(x[1] for x in sample)*F(1,len(sample))
    ss=sum((x[1]-mid)**2 for x in sample)
    st=sum((x[1]-mid)*x[2] for x in sample)
    sd=sum(abs(x[1]-mid) for x in sample)
    return dict(lower=(T-t-wiggle)*g/N,upper=(T-t+wiggle)*G/N,
                g=g,G=G,L=g/N,H=G/N,w=wiggle,err=e+E,ss=ss,st=st,sd=sd)

def pair_fail(q,idx):
    # Tightest lower bound from this list of first/last time differences.
    a=max(((q[i]['lower']-q[j]['upper'])/(2*(q[i]['L']+q[j]['H'])),P[i]+P[j])
          for i in idx for j in idx)
    b=max(((q[i]['lower']-q[j]['upper'])/(q[i]['L']*q[i]['err']+q[j]['H']*q[j]['err']),P[i]+P[j])
          for i in idx for j in idx)
    return max(F(0),a[0])*DAY,a[1],max(F(0),b[0]),b[1]

def pooled(q):
    # Lower SSE after removing a separate constant per planet.
    # For each box the active penalties are affine before squaring.
    terms=[]
    for x in q:
        y=x['st'];ss=x['ss']
        error=x['w']*x['sd']/2
        terms.extend([(ss/x['G'],-y-error,ss),(-ss/x['g'],y-error,ss)])
    knots=sorted(set([MINTIME,MAXTIME]+[-b/a for a,b,h in terms if MINTIME<-b/a<MAXTIME]))
    values=[]
    for lo,hi in zip(knots,knots[1:]):
        m=(lo+hi)/2
        active=[(a,b,h) for a,b,h in terms if a*m+b>0]
        A=sum(a*a/h for a,b,h in active)
        B=sum(a*b/h for a,b,h in active)
        x=max(lo,min(hi,-B/A)) if A else lo
        values.append(sum(max(a*x+b,0)**2/h for a,b,h in terms))
    return min(values)

def gap_anchor(q,tr,allow):
    # No absolute JWST date enters. Propagate from the last b,h training epochs.
    b=tr[0][-1];h=tr[6][-1]
    db,dh=1964-b[1],140-h[1]
    assert (db,dh)==(1006,81)
    slo=dh/q[6]['G']-db/q[0]['g']
    shi=dh/q[6]['g']-db/q[0]['G']
    delta=q[6]['w']+q[0]['w']+2*allow/DAY
    return ((h[2]-b[2]+min(MINTIME*slo,MAXTIME*slo)-delta)*DAY,
            (h[2]-b[2]+max(MINTIME*shi,MAXTIME*shi)+delta)*DAY)

def prove(geometry=None):
    d=read('results/global.json')
    if geometry is not None:d=dict(d,event=geometry)
    tr=normalize(read('inputs/spitzer.json')['observations'])
    te=read('inputs/legacy-jwst.json')
    bh=normalize(te['agol'])
    assert bh[2][:2]==(0,1964) and bh[-1][:2]==(6,140)
    gap=(bh[-1][2]-bh[2][2])*DAY
    assert gap==F(te['gap_reductions']['Agol2024'])
    assert len(tr)==157 and len(set(x[:2] for x in tr))==len(tr)
    sample=[sorted((x for x in tr if x[0]==i),key=lambda x:x[1]) for i in range(7)]
    rows=[]
    allow=F(300)
    assert len(d['cells'])==64
    for j,cell in enumerate(d['cells']):
        q=[timescale(cell[i],d['event'][i],sample[i]) for i in range(7)]
        mm,pair,sig,spair=pair_fail(q,[0,1,6])
        bc=pair_fail(q,[0,1])[0]
        a,b=gap_anchor(q,sample,allow)
        record=dict(cell=j,linf_seconds=lower(mm),pair=pair,sigma_box_factor=lower(sig),sigma_pair=spair,
                    rms_seconds=sqrt_lower(pooled(q)*DAY**2/len(tr)),bc_seconds=lower(bc),
                    anchor_gap_seconds=[lower(a),ceil(b)])
        rows.append(record)
    active=[r for r in rows if r['bc_seconds']<=allow]
    assert active
    hi=max(r['anchor_gap_seconds'][1] for r in active)
    result=dict(linf_seconds=min(x['linf_seconds'] for x in rows),rms_seconds=min(x['rms_seconds'] for x in rows),
        sigma_factor=min(x['sigma_box_factor'] for x in rows),anchor_count=len(active),
        active_cells=[x['cell'] for x in active],max_gap_seconds=hi,observed=gap,allowance_seconds=allow)
    print('Minimum over all mass cells', {k:float(v) if isinstance(v,F) else v for k,v in result.items()})
    assert result['linf_seconds']>allow and result['sigma_factor']>5
    assert hi<min(map(F,te['gap_reductions'].values()))-allow
    return dict(summary=result,boxes=rows)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--record',action='store_true')
    opts=ap.parse_args()
    proof=prove()
    out=(json.dumps(proof,sort_keys=True,indent=1,default=str)+'\n').encode()
    target=HERE/'results/exclusion.json'
    if opts.record:target.write_bytes(out)
    assert out==target.read_bytes()
    print('Exact exclusion',sha256(out).hexdigest())

