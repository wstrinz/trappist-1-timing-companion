"""Rigorous signed C0 controls of the full shooting predictor at fixed shared mass."""
from closure import *
from pilot31 import step
def box(v):return v.str(ctx.prec//3+12,more=True)
def trial(par):
    p=read(ROOT/"predictor.json")
    mm=m[:];mm[3]+=par
    xx=[[v+par*a(q) for v,q in zip(x,d)] for x,d in zip(X,p["knot_slope"])]
    return xx,mm,T+par*a(p["period_slope"]),par*a(p["angle_slope"])
def integrate(k,sign):
    ctx.prec=224
    par=delta*sign;xx,mm,period,angle=trial(par)
    v=xx[k][14:];drift=[sum(mm[i+1]*v[2*i+j] for i in range(7))/sum(mm) for j in (0,1)]
    y=xx[k][:14]+[v0-drift[i%2] for i,v0 in enumerate(v)]
    h=period/(72*64);sep=A(100)
    for s in range(64):
        y,tube=step(y,h,mm,lam,18)
        q=[[A(0),A(0)]]+[tube[i:i+2] for i in range(0,14,2)]
        for i in range(8):
            for j in range(i):
                dx,dy=q[i][0]-q[j][0],q[i][1]-q[j][1]
                sep=min(sep,(dx*dx+dy*dy).lower())
    assert sep>0
    v=y[14:];star=[-sum(mm[i+1]*v[2*i+j] for i in range(7))/mm[0] for j in (0,1)]
    y=y[:14]+[v0-star[i%2] for i,v0 in enumerate(v)]
    if k==71:y=rot(nominal_rot(y),angle.cos(),angle.sin())
    r=[p-q for p,q in zip(y,xx[(k+1)%72])]
    out=dict(panel=k,sign=sign,predictor_sha=sha(ROOT/"predictor.json"),endpoint=list(map(box,y)),signed=list(map(box,r)),
             min_square_separation=box(sep),period=box(period),extra_clockwise_angle=box(angle))
    if k==71:
        G=gradients([p.union(q) for p,q in zip(y,xx[0])],mm)
        out["closing_minor"]=box(cut(G,[0,1],omit).det())
        assert not A(out["closing_minor"]).contains(0)
        out["phase"]=[box(xx[0][i]-X[0][i]) for i in phase]
        out["level_defects_from_nominal_center"]=[box(p-q) for p,q in zip(invariants(xx[0],mm),invariants(X[0],m))]
    dest=ROOT/"endpoint-tapes";dest.mkdir(exist_ok=True)
    path=dest/f"{k:02}-{sign:+}.json";tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(out,indent=1));tmp.replace(path)
    print("validated",k,sign,"residual",float(max(abs(v).upper() for v in r)),flush=True)
if __name__=="__main__":
    for k in range(int(sys.argv[1]),int(sys.argv[2])):
        for sgn in map(int,sys.argv[3:]):integrate(k,sgn)
