"""Score the original E36 regional tape set against the bordered preconditioner."""
from nominal_inverse import *
import os
for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[var]="1"
import numpy as np

def evaluate(regional=False,mixed=False):
    ctx.prec=896
    border=Border();idx=range(28);physical=[j for j in idx if j not in phase]
    eye=identity(28);C=cut(border.D[-1]-border.H,rows,idx)
    U=cut(border.G,range(2),idx)*border.H
    ci=M(C.tolist()+U.tolist()).inv()
    levels=-cut(ci,idx,[26,27]);base=[border.D[i] for i in range(72)]+[cut(eye,[25,27],idx)]
    base[0]=cut(base[0],physical,idx)
    prefix=[eye]
    for block in Astep:prefix.append(block*prefix[-1])
    pi=[b.inv() for b in prefix]
    rho=a(score["rho"]);theta=A(0,rho.upper())
    x=[v if i in (phase if regional else chart["anchors"]) else v+A(0,rho.upper()) for i,v in enumerate(X[0])]
    mm=m[:]
    if regional:mm[3]+=A(0,a("1e-19").upper())
    gerr=cut(gradients(x,mm),range(2),physical)-cut(border.G,range(2),physical)
    angle_err=vec([v-w for v,w in zip(clockwise(x),clockwise(X[0]))])
    assert sum(b.nrows() for b in base)==2016
    ctx.prec=224
    levelmap=[b*levels for b in base]
    # Group state coordinates by knot, followed by time and angle. Float
    # weights are proposals; every accepted weight is converted back to an
    # exact dyadic and the row inequalities are scored with Arb.
    grouped=M(2016,74);inverse_seams=[A(0)]*2016;inverse_levels=[]
    time_sum=[A(0)]*2016
    for sol in levelmap:
        inverse_levels.extend(sum(abs(v).upper() for v in row) for row in sol.tolist())
    for k in range(72):
        cols=dict(score["per_panel"][k]["cols"])
        if not k:cols[0]="b82d7e786599274b21ebc0cba85fe721e1cd5d7fce5af4fd46cece7249eab225"
        allowed=list(idx) if k else physical
        err=[];times=None
        for j in allowed:
            if regional and k==0:
                tap=read(ROOT/"extended-tapes"/f"planar0-{j:02}.json")
                assert (tap["rho"],tap["center"],tap["mass_halfwidth"])==(score["rho"],score["center"],"1e-19")
                err.append([A(v)-Astep[k][i,j] for i,v in enumerate(tap["column"])])
                continue
            path=SCRATCH/("orbit-e37-planar-jobq" if k==j==0 else "orbit-e36-day-20261127")/"cols"/f"{k:02}-{j:02}.json"
            tape=pinned(path,cols[j])
            col=list(map(iv,tape["derivative"]))
            if regional and k==71:col=rot(col,theta.cos(),theta.sin())
            err.append([v-Astep[k][i,j] for i,v in enumerate(col)])
            tc=list(map(iv,tape["time"]))
            times=tc if times is None else [v.intersection(w) for v,w in zip(times,tc)]
        if regional and k==0:
            times=list(map(A,read(ROOT/"extended-tapes/planar0-28.json")["column"]))
        if regional and k==71:
            times=rot(times,theta.cos(),theta.sin())
            y=rot(list(map(iv,tape["state"])),theta.cos(),theta.sin())
            angle_err=vec([v-w for v,w in zip(clockwise(y),clockwise(X[0]))])
        E=M(err).transpose()
        dt=vec(times)-timecol[k]
        W=-cut(ci,idx,range(26))*cut(prefix[-1]*pi[k+1],rows,idx)
        offset=0
        for j,b in enumerate(base):
            R=b*W
            if k<j<72:R+=prefix[j]*pi[k+1]
            q=R*E
            if k==0:q+=levelmap[j]*gerr
            t=R*dt
            angle_column=R*angle_err if k==71 else None
            for l,(erow,rrow) in enumerate(zip(q.tolist(),R.tolist())):
                i=offset+l
                grouped[i,k]=sum(v.abs_upper() for v in erow).upper()
                inverse_seams[i]+=sum(v.abs_upper() for v in rrow)
                time_sum[i]+=t[l,0]
                if angle_column is not None:grouped[i,73]=angle_column[l,0].abs_upper()
            offset+=b.nrows()
        assert offset==2016
    for i,v in enumerate(time_sum):grouped[i,72]=v.abs_upper()
    indices=[k for k in range(72) for _ in (physical if k==0 else idx)]+[72,73]
    coeff=grouped.tolist()
    def score_weights(w):
        wx=[a(F.from_float(float(v))) for v in w]
        q=max((sum(v*x for v,x in zip(row,wx))/wx[g]).upper() for row,g in zip(coeff,indices))
        return q,wx
    q,weights=score_weights(np.ones(74));raw=q
    mat=np.array([[float(v) for v in row] for row in coeff]);group=np.array(indices)
    w=np.ones(74)
    for _ in range(100):
        y=mat@w
        nw=np.array([max(1e-25,max(y[group==k])) for k in range(74)])
        w=np.sqrt(w*nw);w/=max(w)
    q1,w1=score_weights(w)
    if q1<q:q,weights=q1,w1
    out=dict(q_upper=box(q),unweighted_upper=box(raw),weights=[box(v) for v in weights],
             seam_preconditioner_norm=box(max(v.upper() for v in inverse_seams)),
             level_preconditioner_norm=box(max(v.upper() for v in inverse_levels)),pass_at_nominal=bool(q<1),
             center=score["center"],chart=score["chart"],rho=score["rho"],
             scope=("augmented regional Jacobian with released entrance scale, two levels and free angle"
                    if regional else "augmented Jacobian at the exact E36 root"))
    if q<1:
        s=max((v/weights[g]).upper() for v,g in zip(inverse_seams,indices))*max(weights)/(1-q)
        l=max((v/weights[g]).upper() for v,g in zip(inverse_levels,indices))*max(weights)/(1-q)
        out.update(seam_inverse=box(s.upper()),level_inverse=box(l.upper()),shooting_inverse=box((s+l).upper()))
    if regional:
        anchor=read(ROOT/"local-certificate.json");h2=A(anchor["flow_second_bound"])
        cross_mass=h2;pure_mass=h2
        if mixed:
            tapes=[read(ROOT/"mixed-mass"/f"{k:02}.json") for k in range(72)]
            assert all((t["panel"],t["mass_halfwidth"],t["radius"],t["center"])==(k,"1e-19",score["rho"],score["center"])
                       for k,t in enumerate(tapes))
            cross_mass=min(h2,max(A(t["mixed_operator_upper"]) for t in tapes))
            pure_mass=min(h2,max(A(t["pure_mass_second_upper"]) for t in tapes))
        out.update(cross_mass=box(cross_mass),pure_mass_second=box(pure_mass))
        controls=read(ROOT/"nominal-linear-predictor.json");pred=read(ROOT/"predictor.json")
        assert controls["predictor_sha"]==sha(ROOT/"predictor.json")
        errors=[]
        for k in range(72):
            direct=ROOT/"extended-tapes"/f"tangent-{k:02}.json"
            if direct.exists():
                data=read(direct);assert data["predictor_sha"]==controls["predictor_sha"]
                col=list(map(A,data["column"]))
            else:
                mc=read(ROOT/"nominal-domains"/f"{k:02}.json")["mass_column"]
                col=[A(v)+A(w) for v,w in zip(controls["linear_action"][k],mc)]
            errors.extend(col[j].abs_upper() for j in (rows if k==71 else idx))
        es=max(errors);el=max(A(v).abs_upper() for v in controls["level_action"])
        m0,e0=score["preconditioned_error_upper_for_selected_blocks"]["dyadic"]
        reach=rho-a(score["Y_upper"])/(1-A((m0,e0)))
        out["uniform_existence"]=[]
        for qbase,ww in ((raw,[A(1)]*74),(q,weights)):
            if not qbase<1:continue
            sw=max((v/ww[g]).upper() for v,g in zip(inverse_seams,indices))
            lw=max((v/ww[g]).upper() for v,g in zip(inverse_levels,indices))
            sl=max([a(z).abs_upper()/ww[k] for k,row in enumerate(pred["knot_slope"]) for z in row]+
                   [a(pred["period_slope"]).abs_upper()/ww[72],a(pred["angle_slope"]).abs_upper()/ww[73]])
            sens=(1+qbase)*sl+sw*es+lw*el
            rr=reach*a(".99")/max(ww)
            # The terms linear in width also include the mass-dependent
            # variation of the still-archived panels' Jacobians.
            linear=sens+sw*cross_mass*max(ww)*rr
            room=(1-qbase)*rr
            width=min(a("1e-19"),a(".99")*2*room/(linear+(linear**2+2*(sw+lw)*pure_mass*room).sqrt())).lower()
            qc=qbase+sw*cross_mass*max(ww)*width
            inward=rr*(1-qc)-sens*width-(sw+lw)*pure_mass*width**2/2
            assert width>0 and qc<1 and inward>0 and rr*max(ww)<reach
            out["uniform_existence"].append(dict(width=box(width),q=box(qc),slack=box(inward),radius=box(rr)))
    dest="bordered-regional-mixed.json" if mixed else "bordered-regional.json" if regional else "bordered-score.json"
    (ROOT/dest).write_text(json.dumps(out,indent=2))
    print("bordered q",float(raw),float(q),"R seam level",float(max(inverse_seams)),float(max(inverse_levels)),flush=True)
if __name__=="__main__":evaluate(len(sys.argv)>1,len(sys.argv)>1 and sys.argv[1]=="regional-mixed")
