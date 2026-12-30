"""Enclose signed preconditioner rows with panel 71 alone or with all 72 panels."""
from endpoint import *

def matrix_row(mat,i):
    return cut(mat,[i],range(mat.ncols()))

def evaluate(sign,panels):
    ctx.prec=896
    border=Border()
    xx,mm,_,_=trial(delta*sign)
    rho=a(score["rho"])
    rootbox=[v if i in chart["anchors"] else v+A(0,rho.upper()) for i,v in enumerate(X[0])]
    nominal_levels=invariants(rootbox,m)
    levels=[p-q for p,q in zip(invariants(xx[0],mm),nominal_levels)]
    # A separate level-set exclusion tests the whole trial box, even allowing
    # nonzero changes in every free coordinate and an unknown exact nominal root.
    trialbox=[v if i in phase else v+A(0,rho.upper()) for i,v in enumerate(xx[0])]
    J_floor=(invariants(trialbox,mm)[1]-nominal_levels[1]).abs_lower()
    assert J_floor>0
    defects=[[A(0)]*28 for _ in range(72)]
    hashes={};jump=[A(0),A(0)]
    for k in panels:
        path=ROOT/"endpoint-tapes"/f"{k:02}-{sign:+}.json"
        meta=read(path)
        assert (meta["panel"],meta["sign"],meta["predictor_sha"])==(k,sign,sha(ROOT/"predictor.json"))
        hashes[str(k)]=sha(path)
        defects[k]=list(map(A,meta["signed"]))
        assert len(defects[k])==28 and all(z.is_finite() for z in defects[k])
        if len(panels)==72:
            end=list(map(A,meta["endpoint"]))
            dest=xx[(k+1)%72]
            diff=[p-q for p,q in zip(invariants(end,mm),invariants(dest,mm))]
            if k<71:jump=[p+q for p,q in zip(jump,diff)]
            else:
                grad=gradients([p.union(q) for p,q in zip(end,dest)],mm)
                minor=cut(grad,range(2),omit)
                inferred=minor.inv()*(-vec(jump)-cut(grad,range(2),rows)*vec([defects[k][j] for j in rows]))
                assert all((a+b).contains(0) for a,b in zip(jump,diff))
                assert all(v.overlaps(defects[k][j]) for v,j in zip(inferred.entries(),omit))
                ledger=dict(total_jump=[box(a+b) for a,b in zip(jump,diff)],minor=box(minor.det()),
                            omitted_direct=[box(defects[k][j]) for j in omit],
                            omitted_from_conservation=[box(v) for v in inferred.entries()])
    C=cut(border.D[-1]-border.H,rows,range(28))
    U=cut(border.G,range(2),range(28))*border.H
    inv=M([list(r) for r in C.tolist()+U.tolist()]).inv()
    centers=[[z.mid() for z in r] for r in defects]
    pred,_,_=border.solve(centers,[v.mid() for v in levels])
    winner=max(((k,i) for k in range(72) for i in range(28)),key=lambda p:float(abs(pred[p[0]][p[1]].mid())))
    def adjoint(k,i,bordered):
        width=28 if bordered else 26
        h=matrix_row(border.D[k],i) if k is not None else M([[int(j==i) for j in range(28)]])
        c=-cut(h,[0],range(width))*(inv if bordered else border.E)
        weight=M(1,28)
        for j,ix in enumerate(rows):weight[0,ix]=c[0,j]
        total=(c[0,26]*levels[0]+c[0,27]*levels[1]) if bordered else A(0)
        for j in reversed(range(72)):
            if k==j+1:weight[0,i]+=1
            if j in panels:total+=(weight*vec(defects[j]))[0,0]
            weight=weight*Astep[j]
        return total
    slack=a(score["exact_contraction_slack"])
    witness={}
    for tag,k,i,b in [("E36_period",None,25,False),("bordered_period",None,25,True),
                      ("bordered_angle",None,27,True),("bordered_state",*winner,True)]:
        value=adjoint(k,i,b)
        assert value.is_finite()
        witness[tag]=dict(knot=k,coordinate=i,signed=box(value),
                          ratio_to_nominal_slack_lower=box((value.abs_lower()/slack).lower()),
                          excess_over_radius_lower=box((value.abs_lower()-rho).lower()),
                          exceeds_radius=bool(value.abs_lower()>rho))
    assert witness["bordered_state"]["exceeds_radius"]
    out=dict(sign=sign,panels=panels,hashes=hashes,nominal_slack=box(slack),radius=box(rho),
             level_defects=[box(v) for v in levels],J_separation_over_trial_box=box(J_floor),
             preconditioned_rows=witness)
    if len(panels)==72:out["conservation_ledger"]=ledger
    target=ROOT/f"gate-{len(panels)}-{sign:+}.json";target.write_text(json.dumps(out,indent=2))
    print(target.name,{k:float(A(v["signed"]).mid()) for k,v in witness.items()},flush=True)

if __name__=="__main__":
    panels=[71] if sys.argv[1]=="closing" else list(range(72))
    for sign in [-1,1]:evaluate(sign,panels)
