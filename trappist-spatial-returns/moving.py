"""Knotwise linear and adjoint comparisons with individual Kepler rotations."""
import argparse
from spatial import (A,M,ctx,eye,sharp,norm,nominal,mid,transpose,planar_panel,
                     normal_panel,HERE,pinned,a)
from metric import mass_metric
from transport import rounded,save_or_replay

def body_caps(B,x,planar,adjoint):
    size=2 if planar else 1
    result=[]
    row=B.tolist()
    for k in range(7):
        indices=[i*size+j for i in (k,k+7) for j in range(size)]
        block=M([row[i] for i in indices])
        if planar:
            px,py=x[2*k:2*k+2]
            vx,vy=x[14+2*k:16+2*k]
            column=[-vy,vx,py,-px] if adjoint else [py,-px,vy,-vx]
            direction=M([[c] for c in column])
            coeff=transpose(direction)*block/sum(c*c for c in column)
            result.append((norm(coeff),sharp(block-direction*coeff)))
        else:
            result.append((A(0),sharp(block)))
    return result

def moving_gains(block,segments):
    planar=block=="planar"
    S,W,err,P,G,L,N,O=mass_metric(planar)
    embed=S/(1-err).sqrt()
    extract=W*(a("1.0426")*(1+err)).sqrt()
    ctx.prec=768
    knots,period=nominal()
    panels=[planar_panel(k) if planar else normal_panel(k,knots) for k in range(72)]
    forward=[embed]
    adjoint=[transpose(extract)]
    # Propagate the midpoint of the initial operator instead of wrapping
    # the uncertain lift through 72 products. Include the initial error below.
    forward[0]=mid(forward[0])
    adjoint[0]=mid(adjoint[0])
    for k in range(72):
        forward.append(mid(panels[k])*forward[-1])
        adjoint.append(transpose(mid(panels[71-k]))*adjoint[-1])
    adjoint.reverse()
    ctx.prec=144
    D=[list(map(a,row)) for row in segments["segments"]]
    eps=[norm(b-mid(b)) for b in panels]
    f0=norm(embed-forward[0])
    a0=norm(transpose(extract)-adjoint[72])
    fe=[eps[k]*norm(forward[k]) for k in range(72)]
    ae=[eps[k]*norm(adjoint[k+1]) for k in range(72)]
    out=[]
    for j,x in enumerate(knots+[knots[0]]):
        f_err=D[j][0]*f0+sum(D[j][k+1]*fe[k] for k in range(j))
        a_err=D[72][j]*a0+sum(D[k][j]*ae[k] for k in range(j,72))
        f=body_caps(forward[j],x,planar,False)
        b=body_caps(adjoint[j],x,planar,True)
        out.append([[rounded(c),rounded(e+f_err),rounded(v),rounded(w+a_err)]
                    for (c,e),(v,w) in zip(f,b)])
    return out

def verify(write):
    from bounds import TRANSPORT_PINS
    result={}
    for block in ("planar","normal"):
        summary=pinned(HERE/(block+"-transport.json"),TRANSPORT_PINS[block])
        result[block]=moving_gains(block,summary)
    save_or_replay(HERE/"rotations.json",result,write)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    verify(parser.parse_args().write)
