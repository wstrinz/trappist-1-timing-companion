"""A posteriori moving frames for the continuous v2 planet-d range."""
import os
for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[variable]='1'
import json, hashlib, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from flint import arb as A, arb_mat as M, arb_series as Series, ctx
import range_section as sec
from range_section import FULL_SHA, ORBIT, HERE
if not __debug__: raise RuntimeError("Assertions required")
a=sec.audit_module().rational
eye=sec.audit_module().identity
read=sec.audit_module().checked
SCALE=10**11
D=16
INVERSE_DEGREE=10
ANGLE=F('0.51')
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
    # Cardinal polynomials in z=s, exact rational interpolation nodes.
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
    sec.coverage(f,range(8))
    assert len(docs)==len(poly['nodes'])==13
    # Euclidean error from l2 of the row-error vector, then worst cell.
    lookup={hashlib.sha256(p.read_bytes()).hexdigest():p for p in
            (ORBIT/'family-columns').glob(f'{name}-*/??/bound*.json')}
    err=[A(0)]*72
    for c in f['cells']:
        left,right=map(F,c['interval'])
        for k,key in enumerate(c['derivative_bounds'][name]):
            q=read(lookup[key],key)
            assert q['panel']==k and q['mode']==name and q['models']==segments['models']
            assert q['polynomial']==f['polynomial'] and F(q['state_radius'])==F(f['radius'])
            l,h=map(F,q['normalized_interval'])
            assert l<=left<right<=h
            rows=[A(x).abs_upper() for x in q['row_error']]
            assert len(rows)==(28 if planar else 14)
            err[k]=max(err[k],sum(x*x for x in rows).sqrt().upper())
    card=poly_weights(list(map(F,poly['nodes'])))
    return [fit(card,[M([[A(x) for x in row] for row in ds[k]]) for ds in docs]) for k in range(72)],err

def entrance_models(planar):
    """Taylor's theorem on the polynomial entrance plus any constant tube offset."""
    audit=sec.audit_module()
    chart,poly,anchor,_,field_pin=sec.inputs(audit)
    def evaluate(z):
        s=Series([z,1])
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
        for k in range(1,min(len(p),INVERSE_DEGREE+1)):
            b.append(-b[0]*sum((p[i]*b[k-i] for i in range(1,k+1)),M(b[0].nrows(),b[0].nrows())))
        inverses.append(b)
    pn=[[fro(x) for x in r] for r in pref]
    qn=[[fro(x) for x in r] for r in inverses]
    defect=max(discarded(u,v,INVERSE_DEGREE) for u,v in zip(pn,qn))
    inverse=max(sum(row).upper() for row in qn)
    test=defect+inverse*sum(defects)
    # Enclose transitions before taking the uniform maximum.
    if not test<1:raise ValueError(f"inverse test {test}, tail {defect}, max inverse {inverse}")
    with ctx.workprec(112):
        model=[[A(0)]*j+[A(1)] for j in range(73)]
        for j,p in enumerate(pref):
            for i in range(j):
                q=inverses[i]
                y=fro(p[0]*q[0])
                if i:
                    y+=fro(p[1]*q[0]+p[0]*q[1])
                    y+=fro(p[2]*q[0]+p[1]*q[1]+p[0]*q[2])
                    y+=discarded(pn[j],qn[i],2)
                else:y+=sum(pn[j][1:])
                model[j][i]=y.upper()
        m=(max(map(max,model))/(1-test)).upper()
        raw=[[A(0)]*j+[A(1)] for j in range(73)]
        for j in range(73):
            for i in range(j):
                rel=discarded(pn[i],qn[i],INVERSE_DEGREE)+sum(qn[i])*sum(defects[i:j])
                raw[j][i]=(model[j][i]+m*rel).upper()
        ans=[[A(0)]*j+[A(1)] for j in range(73)]
        for j in range(73):
            for i in range(j):
                ans[j][i]=(raw[j][i]+sum(raw[j][k+1]*epsilon[k]*ans[k][i] for k in range(i,j))).upper()
    print('segment inverse defect',float(test),'model cap',float(m),'physical cap',float(max(map(max,ans))),flush=True)
    return ans,test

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
        assert len(saved['nodes'])==len(saved['S'])==len(saved['W'])==9
        ambient,free=(28,24) if planar else (14,12)
        for key,n,m in [('S',ambient,free),('W',free,ambient)]:
            assert all(len(x)==n and all(len(row)==m for row in x) for x in saved[key])
        nodes=[F(t) for t in saved['nodes']]
        assert len(set(nodes))==9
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
    nodes=[F(int(round(np.cos(np.pi*k/8)*2**26)),2**26) for k in range(9)]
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

def partial(u,v,n=5):
    p=times(u[:n+1],v[:n+1],n)
    tail=discarded([fro(x) for x in u],[fro(x) for x in v],n)
    return p,tail

def product_bound(u,v):
    x,tail=partial(u,v)
    return (small_bound(x)+tail).upper()

def knot_directions(j,i,adjoint):
    audit=sec.audit_module()
    _,poly,anchor,_,_=sec.inputs(audit)
    offset=28*(j%72)
    def coordinate(k,l):
        if offset==0 and k in (1,5):
            return a(poly['exact_phase'][str(k)]) if l==0 else A(0)
        return a(poly['coefficients'][l][offset+k])+(A(0,a(anchor['shooting_radius']).upper()) if l==0 else 0)
    out=[]
    for l in range(13):
        x,y,u,v=[coordinate(2*i+k,l) for k in (0,1,14,15)]
        r=[-v,u,y,-x] if adjoint else [y,-x,v,-u]
        out.append(M([[t] for t in r]))
    return out

def body_caps(product,tail,j,planar,adjoint):
    rows=[v.tolist() for v in product]
    out=[]
    size=2 if planar else 1
    for i in range(7):
        indices=[k*size+l for k in (i,i+7) for l in range(size)]
        block=[M([m[k] for k in indices]) for m in rows]
        if planar:
            # A polynomial fit, followed by a full signed residual bound.
            d=knot_directions(j,i,adjoint)
            dot=times(tr(d),block,3)
            den=[x[0,0] for x in times(tr(d),d,3)]
            assert den[0]>0
            alpha=[]
            for k,x in enumerate(dot):
                for t in range(k):x-=alpha[t]*den[k-t]
                alpha.append(x/den[0])
            residual=times(d,alpha)
            for k,x in enumerate(block):residual[k]-=x
            coeff=small_bound(alpha)
        else:
            residual=block
            coeff=A(0)
        out.append((coeff,(small_bound(residual)+tail).upper()))
    return out

def strings(x):
    if isinstance(x,list):return [strings(v) for v in x]
    if isinstance(x,dict):return {k:strings(v) for k,v in x.items()}
    return str(cap(x))

def angle_bound(T,loss,dual):
    """Bound rho(A-I) directly in moving coordinates on closed intervals."""
    goal=2*(a(ANGLE)/2).sin()
    for parts in (8,32,128):
        caplist=[]
        for j in range(parts):
            z=a(F(2*j-parts,parts)).union(a(F(2*j+2-parts,parts)))
            V=T[-1]
            for B in reversed(T[:-1]):V=B+z*V
            X=V.mid()
            gram=X.transpose()*X
            for _ in range(9):gram=gram*gram
            model=rowsum(gram).root(1024)+fro(V-X)
            chord=((model+loss)/(1-dual)).upper()
            caplist.append(chord)
            if chord>=goal:break
        print('spectral subintervals',parts,'chord',float(max(caplist)),'goal',float(goal),flush=True)
        if len(caplist)==parts and max(caplist)<goal:
            assert a(cap(max(caplist)))<goal
            return dict(physical_loss=loss,chords=caplist,chord=max(caplist))
    raise ArithmeticError(f"direct chord inclusion failed: {max(caplist)} >= {goal}")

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
    del panels
    seg,test=segment_test(prefix,df,eps)
    ctx.prec=144
    S,W=proposal(planar,P,O,prefix[-1],regenerate)
    Z=times(P,S)
    H=times(tr(Z),O)
    Wp=times(W,P)
    dim=S[0].ncols()
    assert dim==(24 if planar else 12) and len(seg)==len(prefix)==len(suffix)==73
    f=times(Wp,Z);f[0]-=eye(dim)
    dual=small_bound(f)
    assert dual<1
    skew=small_bound(times(H,Z))
    T=times(H,times(prefix[-1],Z))
    K=[(v+v.transpose())/2 for v in T]
    K[0]-=eye(dim)
    base=small_bound(K)
    print("metric model",float(base),"dual",float(dual),"form",float(skew),flush=True)
    ez=small_bound(Z)
    fp=[];motions=[]
    for j,x in enumerate(prefix):
        p,q=partial(x,Z)
        fp.append((small_bound(p)+q).upper())
        motions.append(body_caps(p,q,j,planar,False))
    defects=[(e*y+ez*q).upper() for e,y,q in zip(eps,fp[:-1],df,strict=True)]
    forward=[sum((seg[j][k+1]*defects[k] for k in range(j)),A(0)).upper() for j in range(73)]
    outgoing=[(x+y).upper() for x,y in zip(fp,forward)]
    def tail(L,save=False):
        op=small_bound(L)
        b=[];caps=[]
        for j,x in enumerate(suffix):
            p,q=partial(L,x)
            b.append((small_bound(p)+q).upper())
            if save:caps.append(body_caps(tr(p),q,j,planar,True))
        errs=[(e*y+op*q).upper() for e,y,q in zip(eps,b[1:],db,strict=True)]
        loss=[sum((seg[k][j]*errs[k] for k in range(j,72)),A(0)).upper() for j in range(73)]
        return [(v+u).upper() for v,u in zip(b,loss)],loss,caps
    adj=tail(H)[0]
    physical=sum(x*y for x,y in zip(defects,adj[1:])).upper()
    err=(base+physical).upper()
    print("metric physical",float(physical),"total",float(err),"raw",float(max(outgoing)),flush=True)
    assert err<1
    scale=((1+err)/(1-a(ANGLE)**2/6)).sqrt().upper()
    weight=(1-err).sqrt().lower()
    left=(scale/(1-dual)).upper()
    gains,loss,duals=tail(Wp,True)
    shifted=prefix[-1].copy()
    shifted[0]=shifted[0]-eye(shifted[0].ncols())
    chord_model=times(Wp,times(shifted,Z))
    spectrum=angle_bound(chord_model,sum(x*y for x,y in zip(defects,gains[1:],strict=True)).upper(),dual)
    motion=[]
    for j in range(73):
        row=[]
        for (u,v),(w,t) in zip(motions[j],duals[j],strict=True):
            row.append([u/weight,(v+forward[j])/weight,w*left,(t+loss[j])*left])
        motion.append(row)
    out=dict(segment=max(map(max,seg)),segment_inverse_defect=test,frame_defect=dual,
             metric_model=base,metric_perturbation=physical,metric_defect=err,
             inverse_angle=skew/(1-err),embed=ez/weight,extract=small_bound(Wp)*left,
             prefix=max(outgoing)/weight,suffix=max(gains)*left)
    if planar:
        event=tail(B)[0]
        linear=small_bound(times(B,times(prefix[-1],Z)))+sum(x*y for x,y in zip(defects,event[1:]))
        out.update(event_linear=linear/weight,event_suffix=max(event))
    print(name,{k:float(v) for k,v in out.items()},flush=True)
    out.update(segments=seg,prefixes=[v/weight for v in outgoing],suffixes=[v*left for v in gains],
               rotations=motion,panel_errors=eps,spectrum=spectrum)
    if planar:out['event_suffixes']=event
    return strings(out)

def certify(regenerate=False):
    return {b:check(b=='planar',regenerate) for b in ('planar','normal')}

if __name__=='__main__':
    if sys.argv[1:] not in ([],['--new-proposals'],['--save']):raise SystemExit('unexpected options')
    result=certify(sys.argv[1:]==['--new-proposals'])
    path=HERE/'frames.json'
    if sys.argv[1:] in (['--new-proposals'],['--save']):
        path.write_bytes((json.dumps(result,indent=2,sort_keys=True)+'\n').encode())
    else:
        assert result==json.loads(path.read_bytes())
    print("frames verified",hashlib.sha256(path.read_bytes()).hexdigest())

