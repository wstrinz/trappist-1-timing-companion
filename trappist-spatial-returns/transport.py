"""Signed spatial transport on 72 panels of the exact nominal orbit."""
import argparse
from math import floor, log10
from spatial import (HERE,ctx,A,M,a,eye,norm,sharp,mid,nominal,planar_panel,
                     normal_panel,invleft,transpose,mag,rowsum,json,hashlib)
from metric import mass_metric,SCALE
from fractions import Fraction as F

def rounded(v):
    """Upward to 11 significant decimal places, with exact integer verification."""
    assert v.is_finite() and v>=0
    if v.is_zero():return "0"
    exponent=floor(log10(float(v)))+1
    scale=F(10)**(11-exponent)
    number=int((v*a(scale)).upper().ceil().unique_fmpz())
    while not v<=a(F(number)/scale):number+=1
    return str(F(number)/scale)

def measures(block):
    planar=block=="planar"
    S,W,err,P,G,L,N,O=mass_metric(planar)
    # c * sym(Omega A) <= c * Omega log(A) <= 1.0426 c * sym(Omega A).
    embed=S/(1-err).sqrt()
    extract=W*(a("1.0426")*(1+err)).sqrt()
    ctx.prec=768
    knots,T=nominal()
    mats=[planar_panel(k) if planar else normal_panel(k,knots) for k in range(72)]
    centers=list(map(mid,mats))
    prefix=[eye(S.nrows())]
    for m in centers:prefix.append(m*prefix[-1])
    inverse=[p.inv() for p in prefix]
    ctx.prec=120
    # All following inequalities use upper endpoints.
    eps=[norm(m-p) for m,p in zip(mats,centers)]
    # Only use the Duhamel recurrence for scalar operator errors. Signed
    # products come first, including the metric and gauge factors.
    n=len(prefix)
    X=[[A(0)]*n for j in range(n)]
    for j in range(n):
        X[j][j]=A(1)
        for i in range(j):
            X[j][i]=norm(prefix[j]*inverse[i])
    D=[[A(0)]*n for j in range(n)]
    for j in range(n):
        for i in range(j+1):
            D[j][i]=(X[j][i]+sum(X[j][k+1]*eps[k]*D[k][i] for k in range(i,j))).upper()
    assert max(max(row) for row in D)<(1600 if planar else 100)
    U=[]
    for j in range(n):
        e=sum(X[j][k+1]*eps[k]*U[k] for k in range(j))
        U.append((sharp(prefix[j]*embed)+e).upper())
    tails=[prefix[-1]*v for v in inverse]
    def backward(B):
        y=[sharp(B*t) for t in tails]
        return [(y[i]+sum(y[k+1]*eps[k]*D[k][i] for k in range(i,72))).upper() for i in range(n)]
    Z=backward(extract)
    out=dict(block=block,scale=SCALE,metric_defect=rounded(err),embed=rounded(sharp(embed)),
             extract=rounded(sharp(extract)),level=rounded(sharp(L)),eps=rounded(max(eps)),
             prefix=list(map(rounded,U)),suffix=list(map(rounded,Z)),
             segments=[list(map(rounded,row[:j+1])) for j,row in enumerate(D)])
    if planar:
        Aplus=invleft(N)
        y=backward(Aplus)
        out.update(event=rounded(sharp(Aplus)),event_suffix=list(map(rounded,y)),
                   event_linear=rounded(sharp(Aplus*prefix[-1]*embed)+sum(
                       y[k+1]*eps[k]*U[k] for k in range(72))))
    print(block,"max signed segment",float(max(max(row) for row in D)),"prefix",float(max(U)),
          "suffix",float(max(Z)),"event",out.get("event_linear"),flush=True)
    return out

def save_or_replay(path,result,write):
    if write:
        tmp=path.with_suffix(".tmp")
        tmp.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n",encoding="utf-8")
        tmp.replace(path)
    else:
        assert result==json.loads(path.read_bytes()),path
    print(path.name,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    options=parser.parse_args()
    import bounds, moving, body
    rotations={}
    pins={}
    for block in ["planar","normal"]:
        result=measures(block)
        path=HERE/(block+"-transport.json")
        save_or_replay(path,result,options.write)
        pins[block]=hashlib.sha256(path.read_bytes()).hexdigest()
        rotations[block]=moving.moving_gains(block,result)
    save_or_replay(HERE/"rotations.json",rotations,options.write)
    if options.write:
        # Bootstrap the downstream records from the data just generated.
        bounds.TRANSPORT_PINS=pins
        body.ROTATION_SHA=hashlib.sha256((HERE/"rotations.json").read_bytes()).hexdigest()
    data=bounds.transport_inputs()
    save_or_replay(HERE/"body-gains.json",body.build_budget(data),options.write)
