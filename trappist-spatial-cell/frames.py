"""A posteriori moving frames for the whole closed planet-d cell."""
import os
for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[variable]='1'
import json, hashlib, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from flint import arb as A, arb_mat as M, arb_series as Series, ctx
import section as sec
from section import FULL_SHA, ORBIT, HERE
if not __debug__: raise RuntimeError("Assertions required")
a=sec.audit_module().rational
eye=sec.audit_module().identity
read=sec.audit_module().checked
SCALE=10**11
D=8
def cap(x):
    assert x.is_finite() and x>=0
    if x.is_zero():return F(0)
    p=10**12
    return F(int((x*p).upper().ceil().unique_fmpz()),p)
def fro(x):return sum(v.abs_upper()**2 for v in x.entries()).sqrt().upper()
def rowsum(x):return max(sum(v.abs_upper() for v in r).upper() for r in x.tolist())
def norm(x):
    b=x.transpose()*x if x.ncols()<=x.nrows() else x*x.transpose()
    return rowsum(b).sqrt().upper()
def sharp(x):
    b=x.transpose()*x if x.ncols()<=x.nrows() else x*x.transpose()
    v=b.mid()
    assert v==v.transpose()
    e=rowsum(b-v)
    for _ in range(4):v=v*v
    return (rowsum(v).root(16)+e).sqrt().upper()
def tr(p):return [v.transpose() for v in p]
def pt(x):return np.array([[float(v.mid()) for v in row] for row in x.tolist()])
def mn(z):return M(z.tolist())
def add(u,v):return [a+b for a,b in zip(u,v,strict=True)]
def times(u,v,n=None):
    r=min(len(u)+len(v)-1,n+1) if n is not None else len(u)+len(v)-1
    t=[M(u[0].nrows(),v[0].ncols()) for _ in range(r)]
    for i,x in enumerate(u[:r]):
        for j,y in enumerate(v[:r-i]):t[i+j]+=x*y
    return t
def bound(p,fun=norm):
    return sum(fun(v) for v in p).upper()
def hull(p):
    out=p[-1]
    z=A(0,1)
    for x in reversed(p[:-1]):out=x+z*out
    return out
def poly_weights(nodes):
    # Cardinal polynomials in z=6s-1, exact rational interpolation nodes.
    out=[]
    for u in nodes:
        w=[F(1)]
        for v in nodes:
            if u!=v:
                w=[(x-v*y)/(u-v) for x,y in zip([0]+w,w+[0])]
        out.append(list(map(a,w)))
    return list(zip(*out))
def fit(card,mats):
    return [sum((x*v for x,v in zip(row,mats,strict=True)),M(mats[0].nrows(),mats[0].ncols())) for row in card]
def model(planar):
    f=read(ORBIT/'full-range-certificate.json',FULL_SHA)
    poly=read(ORBIT/'family-polynomial.json',f['polynomial'])
    name='planar' if planar else 'normal'
    folder='node-models' if planar else 'normal-models'
    green=read(ORBIT/f'family-{name}-cyclic-green.json',f['shifted'][name])
    segments=read(ORBIT/f'family-{name}-segments.json',green['segments'])
    docs=[]
    for i,digest in enumerate(segments['models']):
        d=read(ORBIT/folder/f'{i:02}.json',digest)
        node=read(ORBIT/'family-nodes'/f'{i:02}.json',d['node_sha'])
        assert F(node['normalized_mass'])==F(poly['nodes'][i]) and d['node']==i
        assert len(d['matrix'])==72
        docs.append(d['matrix'])
    c=f['cells'][4]
    assert c['interval']==['0','1/3'] and len(docs)==len(poly['nodes'])==13
    err=a(c['maximum_panel_errors'][name])*A(28 if planar else 14).sqrt()
    card=poly_weights([6*F(u)-1 for u in poly['nodes']])
    return [fit(card,[M([list(map(a,row)) for row in ds[k]]) for ds in docs]) for k in range(72)],err.upper()

def entrance_models(planar):
    """Taylor's theorem on the polynomial entrance plus any constant tube offset."""
    audit=sec.audit_module()
    chart,poly,anchor,_,field_pin=sec.inputs(audit)
    def evaluate(z):
        s=(Series([z,1])+1)/6
        masses=[Series([A(1)]),*[Series([a(q)]) for q in chart['masses']]]
        masses[3]=masses[3]+s*a(poly['parameter_size'])
        lam=a(chart['lambda_reference'])
        plane=[]
        for j in range(28):
            if j in [1,5]:
                v=Series([a(poly['exact_phase'][str(j)])])
            else:
                v=Series([A(0)])
                for row in reversed(poly['coefficients']):v=v*s+a(row[j])
                v=v+A(0,a(anchor['shooting_radius']).upper())
            plane.append(v)
        d=2 if planar else 1
        zero=Series([A(0)])
        if planar:
            state=[w for x,y in zip(plane[::2],plane[1::2]) for w in (x,y,zero)]
            field=audit.raw_field(state,masses,lam,field_pin)
            clockwise=[w for x,y in zip(plane[::2],plane[1::2]) for w in (y,-x)]
            N=[[field[i],c] for i,c in zip(audit.PLANAR,clockwise)]
        else:
            N=[[y,-x] for x,y in zip(plane[::2],plane[1::2])]
        n=7*d
        O=[[zero for _ in range(2*n)] for _ in range(2*n)]
        for i in range(n):
            for j in range(n):
                x,y=masses[1+i//d],masses[1+j//d]
                if i%d==j%d:
                    b=((x if i==j else zero)-x*y/sum(masses))*SCALE
                    O[i][n+j],O[n+j][i]=b,-b
        def mul(B,C):
            return [[sum(v*w for v,w in zip(r,t)) for t in zip(*C)] for r in B]
        def inverse(G):
            det=G[0][0]*G[1][1]-G[0][1]*G[1][0]
            assert det[0]>0
            return [[G[1][1]/det,-G[0][1]/det],[-G[1][0]/det,G[0][0]/det]]
        nt=list(zip(*N))
        g=mul(nt,O)
        gt=list(zip(*g))
        part=mul(mul(gt,inverse(mul(g,gt))),g)
        if planar:
            B=mul(inverse(mul(nt,N)),nt)
            other=mul(N,B)
        else:B=[[zero for _ in range(2*n)] for _ in range(2)]
        P=[[int(i==j)-part[i][j]-(other[i][j] if planar else 0) for j in range(2*n)] for i in range(2*n)]
        return P,O,B
    old=ctx.cap
    try:
        ctx.cap=D+1
        mid=evaluate(A(0))
        wide=evaluate(A(0,1))
        def extract(p,q):
            assert all(v.prec>D and all(v[k].is_finite() for k in range(D+1))
                       for table in (p,q) for r in table for v in r)
            return [M([[v[k] for v in r] for r in (p if k<D else q)]) for k in range(D+1)]
        return tuple(extract(p,q) for p,q in zip(mid,wide))
    finally:ctx.cap=old


def discarded(u,v,n=D):
    return sum((x*y for i,x in enumerate(u) for j,y in enumerate(v) if i+j>n),A(0)).upper()

def products(panels):
    """Truncated prefixes and suffixes, each with a one-panel model defect."""
    n=panels[0][0].ncols()
    mats=[[eye(n)]]
    errors=[]
    for x in panels:
        y=mats[-1]
        errors.append(discarded([fro(v) for v in x],[fro(v) for v in y]))
        mats.append(times(x,y,D))
    return mats,errors

def segment_test(pref,defects,epsilon):
    # Formal inverse coefficients for each prefix. Bound every model
    # transition by one telescoping inequality using these polynomials.
    inverses=[]
    for p in pref:
        b=[p[0].inv()]
        for k in range(1,len(p)):
            b.append(-b[0]*sum((p[i]*b[k-i] for i in range(1,k+1)),M(b[0].nrows(),b[0].nrows())))
        inverses.append(b)
    pn=[[fro(x) for x in r] for r in pref]
    qn=[[fro(x) for x in r] for r in inverses]
    defect=max(discarded(u,v) for u,v in zip(pn,qn))
    inverse=max(sum(row).upper() for row in qn)
    test=defect+inverse*sum(defects)
    # Constant product is signed. Higher orders use scalar convolution.
    with ctx.workprec(100):
        r=A(1)
        for j,p in enumerate(pref):
            for i in range(j):
                y=fro(p[0]*inverses[i][0])
                r=max(r,(y+sum(pn[j][1:])*sum(qn[i])+pn[j][0]*sum(qn[i][1:])).upper())
    assert test<1
    mod=(r/(1-test)).upper()
    drift=(72*mod*epsilon).upper()
    print("segment test",float(r),float(test),float(drift),flush=True)
    assert drift<1
    return (mod/(1-drift)).upper()

def eval_np(p,x):
    out=p[-1]
    for v in reversed(p[:-1]):out=x*out+v
    return out
def proposal(planar,P,O,R,regenerate):
    # A fixed descending pivot order keeps the large directions first.
    # Interpolation is only a proposal; all matrix identities are tested below.
    name='planar' if planar else 'normal'
    path=HERE/(name+'-basis.json')
    if not regenerate:
        saved=json.loads(path.read_bytes())
        assert len(saved['nodes'])==len(saved['S'])==len(saved['W'])==7
        nodes=[F(t) for t in saved['nodes']]
        assert len(set(nodes))==7
        card=poly_weights(nodes)
        def restore(p):
            return fit(card,[M([[a(F.from_float(float.fromhex(y))) for y in row] for row in v]) for v in p])
        return restore(saved['S']),restore(saved['W'])
    p,o,r=([pt(t) for t in poly] for poly in (P,O,R))
    def seed(x):
        pp,oo,rr=[eval_np(poly,x) for poly in (p,o,r)]
        k=pp.T@oo@rr@pp
        return pp,(k+k.T)/2
    n=24 if planar else 12
    basis=np.linalg.eigh(seed(0)[1])[1][:,::-1][:,:n]
    ss=[];ww=[]
    nodes=[F(int(round(np.cos(np.pi*k/6)*2**26)),2**26) for k in range(7)]
    for u in nodes:
        pp,k=seed(float(u))
        b=basis.T@k@basis
        v=pp@basis@np.linalg.inv(np.linalg.cholesky((b+b.T)/2).T)
        ss.append(mn(v))
        ww.append(mn(np.linalg.pinv(v)))
    def encode(p):
        return [[[float(y).hex() for y in row] for row in v.tolist()] for v in p]
    doc=dict(nodes=list(map(str,nodes)),S=encode(ss),W=encode(ww))
    path.write_bytes((json.dumps(doc,separators=(',',':'))+'\n').encode())
    return proposal(planar,P,O,R,False)

def small_bound(x):
    return (sharp(x[0])+sum(fro(v) for v in x[1:])).upper()
def product_bound(u,v):
    # Evaluate low coefficients with signs before taking matrix norms.
    n=3
    p=times(u[:n+1],v[:n+1],n)
    tail=discarded([fro(x) for x in u],[fro(x) for x in v],n)
    return (small_bound(p)+tail).upper()

def check(planar,regenerate=False):
    name='planar' if planar else 'normal'
    print("building",name,flush=True)
    ctx.prec=384
    P,O,B=entrance_models(planar)
    panels,eps=model(planar)
    prefix,df=products(panels)
    back,db=products([tr(x) for x in reversed(panels)])
    suffix=[tr(x) for x in reversed(back)]
    db.reverse()
    seg=segment_test(prefix,df,eps)
    ctx.prec=144
    S,W=proposal(planar,P,O,prefix[-1],regenerate)
    Z=times(P,S)
    H=times(tr(Z),O)
    Wp=times(W,P)
    dim=S[0].ncols()
    f=times(Wp,Z);f[0]-=eye(dim)
    dual=small_bound(f)
    assert dual<1
    J=times(H,Z)
    skew=small_bound(J)
    T=times(H,times(prefix[-1],Z))
    K=[(v+v.transpose())/2 for v in T]
    K[0]-=eye(dim)
    base=small_bound(K)
    print("metric model",float(base),"dual",float(dual),"form",float(skew),flush=True)
    ez=small_bound(Z)
    fp=[product_bound(x,Z) for x in prefix]
    defects=[(eps*y+ez*q).upper() for y,q in zip(fp,df)]
    outgoing=[(v+seg*sum(defects[:k])).upper() for k,v in enumerate(fp)]
    def tail(L):
        op=small_bound(L)
        b=[product_bound(L,x) for x in suffix]
        e=[(eps*y+op*q).upper() for y,q in zip(b[1:],db)]
        return [(v+seg*sum(e[k:])).upper() for k,v in enumerate(b)]
    adj=tail(H)
    physical=sum(x*y for x,y in zip(defects,adj[1:])).upper()
    err=(base+physical).upper()
    print("metric physical",float(physical),"total",float(err),"segment",float(seg),"raw",float(max(outgoing)),flush=True)
    assert err<1
    # sin(x)>=x(1-x^2/6) up to .51. Lifts from K/2 to log metric.
    scale=((1+err)/(1-a('0.51')**2/6)).sqrt().upper()
    weight=(1-err).sqrt().lower()
    left=(scale/(1-dual)).upper()
    suffix_gain=max(tail(Wp))*left
    out=dict(segment=seg,frame_defect=dual,metric_model=base,metric_perturbation=physical,
             metric_defect=err,inverse_angle=skew/(1-err),embed=ez/weight,
             extract=small_bound(Wp)*left,prefix=max(outgoing)/weight,suffix=suffix_gain)
    if planar:
        event=tail(B)
        linear=small_bound(times(B,times(prefix[-1],Z)))+sum(x*y for x,y in zip(defects,event[1:]))
        out.update(event_linear=linear/weight,event_suffix=max(event))
    print(name,{k:float(v) for k,v in out.items()},flush=True)
    return {k:str(cap(v)) for k,v in out.items()}

def certify(regenerate=False):
    return {b:check(b=='planar',regenerate) for b in ('planar','normal')}

if __name__=='__main__':
    result=certify(sys.argv[1:]==['--new-proposals'])
    path=HERE/'frames.json'
    if sys.argv[1:] in (['--write'],['--new-proposals']):
        path.write_bytes((json.dumps(result,indent=2,sort_keys=True)+'\n').encode())
    else:
        assert result==json.loads(path.read_bytes())
    print("frames verified",hashlib.sha256(path.read_bytes()).hexdigest())

