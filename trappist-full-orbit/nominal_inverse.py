"""Certified inverse norm of the fixed-level, variable-time-and-angle shooting
Jacobian at the exact E36 root, including all interior knots.
"""
from endpoint import *
from flint import acb,acb_mat
import os

SCRATCH=Path(os.environ.get("TRAPPIST_ARCHIVE",str(Path(__file__).resolve().parents[1]/"archive")))
REPLAY=SCRATCH/"orbit-combined-replay-20261129"
def iv(pair):
    l,h=(A(tuple(map(int,z))) for z in pair)
    assert l<=h
    return l.union(h)
def norm(B):
    return max(sum(abs(v).upper() for v in row).upper() for row in B.tolist())
def identity(n):
    return M([[int(i==j) for j in range(n)] for i in range(n)])
def pinned(path,digest):
    assert sha(path)==digest,path
    return read(path)
def zz(z):return acb(*(a(F.from_float(float.fromhex(v))) for v in z))

def bounds():
    assert score["all_72"] and score["completed_panels"]==list(range(72))
    archived=pinned(SCRATCH/"orbit-e36-day-20261127"/"score36.json",
                    "fecadca54a45b92090cba301c54cda49edeb64f170cc2f7bb44ba0c473a42c16")
    for key in ("center","chart","rho","witness","per_panel","source_sha256",
                "preconditioned_error_upper_for_selected_blocks"):
        assert score[key]==archived[key],key
    q0,e=score["preconditioned_error_upper_for_selected_blocks"]["dyadic"]
    assert F(score["rho"])*(1-F(q0)*F(2)**e)-F(score["Y_upper"])==F(score["exact_contraction_slack"])>0
    closed=pinned(ROOT/"inputs/conditional-closure.json",
                  "a8f61ea725591ffb4dbe9ed429da8fe0182b58b9b3be3a0691463b8fd27003c1")
    assert closed["center"]==score["center"] and closed["chart"]==score["chart"] and iv(closed["determinant"])<0
    audit=read(REPLAY/"disk-audit.json")
    sp=pinned(REPLAY/"spectrum.json",audit["inputs"]["spectrum.json"])
    qc=pinned(ROOT/"inputs/quotient-chart.json",audit["inputs"]["quotient-chart.json"])
    assert audit["nonreal_unit_roots"]==24 and qc["pivot"]==omit and qc["phase"]==phase
    weights=list(map(a,audit["weights"]))
    V=acb_mat([[zz(z)*w for z,w in zip(r,weights)] for r in sp["proposal"]["v"]])
    dist=[abs(1-zz(z)).lower()-a(r) for z,r in zip(sp["proposal"]["c"],audit["radii"])]
    # Varah's diagonal-dominance bound in the archived weighted eigenbasis.
    assert min(dist)>0
    iq=(norm(V)*norm(V.inv())/min(dist)).upper()
    centers=list(map(zz,sp["proposal"]["c"]))
    diagonal=[1/(z-1) for z in centers]
    n=len(diagonal)
    D=acb_mat([[v if i==j else 0 for j in range(n)] for i,v in enumerate(diagonal)])
    U=M([[A(tuple(z[1]))*weights[j]/weights[i] for j,z in enumerate(row)] for i,row in enumerate(sp["abs_defect"])])
    abs_matrix=lambda a:M([[abs(v).upper() for v in row] for row in a.tolist()])
    Da=abs_matrix(D);W=Da*U
    assert norm(W)<1
    # Exact inverse = (I + D E)^(-1) D in the weighted basis. The Neumann
    # majorant sums the absolute values of every term containing E.
    tail=(identity(n)-W).inv()*W*Da
    Finv=V*D*V.inv()
    err=abs_matrix(V)*tail*abs_matrix(V.inv())
    exactU=M([[Finv[i,j].real+A(0,err[i,j].abs_upper()) for j in range(n)] for i in range(n)])
    extra={0:"b82d7e786599274b21ebc0cba85fe721e1cd5d7fce5af4fd46cece7249eab225",
           1:"e9ff5d9f214cdee170526b36f36ecc1dcbe35b0f86326c6a0b492c339b7955d2",
           5:"e98f437fe487d31723f002bc9313bce1f1f3682853e26f58c4ffbbf1d4a352d9"}
    I=identity(28);prefix=[I];errors=[];period_columns=[]
    pred=read(ROOT/"predictor.json");slope=[vec(list(map(a,row))) for row in pred["knot_slope"]]
    dt_slope=a(pred["period_slope"]);angle_slope=a(pred["angle_slope"])
    tangent_defects=[]
    for k,block in enumerate(score["per_panel"]):
        assert block["panel"]==k
        cols=dict(block["cols"]);cols.update(extra if k==0 else {})
        assert set(cols)==set(range(28))
        panel=[];dt=None
        for j in range(28):
            folder="orbit-e37-planar-jobq" if k==0 and j in extra else "orbit-e36-day-20261127"
            col=pinned(SCRATCH/folder/"cols"/f"{k:02}-{j:02}.json",cols[j])
            assert (col["panel"],col["column"],col["center"],col["chart"])==(k,j,score["center"],score["chart"])
            assert col["source_sha256"]==score["source_sha256"] and col["radius"]==score["rho"]
            panel.append(list(map(iv,col["derivative"])))
            tc=list(map(iv,col["time"]))
            dt=tc if dt is None else [l.intersection(r) for l,r in zip(dt,tc)]
        period_columns.append(max(t.abs_upper() for t in dt))
        jac=M(panel).transpose()
        errors.append(norm(jac-Astep[k]))
        action=jac*slope[k]+vec(dt)*dt_slope-slope[(k+1)%72]
        if k==71:
            entrance=[v if i in chart["anchors"] else v+A(0,a(score["rho"]).upper()) for i,v in enumerate(X[0])]
            action+=vec(clockwise(entrance))*angle_slope
        tangent_defects.append([v.str(32,more=True) for v in action.entries()])
        prefix.append(Astep[k]*prefix[-1])
    inverse=[p.inv() for p in prefix]
    true_caps=[A(1)];prefix_loss=[A(0)]
    for j in range(1,73):
        segment=[norm(prefix[j]*inverse[i]) for i in range(j+1)]
        true_caps.append((max(segment)+sum(segment[k+1]*errors[k]*true_caps[k] for k in range(j))).upper())
        prefix_loss.append(sum(segment[k+1]*errors[k]*(norm(prefix[k])+prefix_loss[k]) for k in range(j)).upper())
    P=max(true_caps)
    x=[v if i in chart["anchors"] else v+A(0,a(score["rho"]).upper()) for i,v in enumerate(X[0])]
    all_grad=gradients(x,m);G=cut(all_grad,range(2),range(28))
    signed_levels=(G*slope[0]+cut(all_grad,range(2),[28])).entries()
    tangent_file=ROOT/"nominal-linear-predictor.json"
    tangent_file.write_text(json.dumps(dict(center=score["center"],predictor_sha=sha(ROOT/"predictor.json"),
                            linear_action=tangent_defects,level_action=[box(v) for v in signed_levels])))
    B=cut(I,range(28),omit)*cut(G,range(2),omit).inv()
    L=M([[iv(v) for v in r] for r in qc["left"]])
    K=M([[iv(v) for v in r] for r in qc["basis"]])
    # The phase generator for positive time is the proxy-coordinate field.
    drift=[sum(m[j+1]*x[14+2*j+i] for j in range(7))/sum(m) for i in (0,1)]
    ff=f(x[:14]+[v-drift[i%2] for i,v in enumerate(x[14:])],m,lam)
    star=[-sum(m[j+1]*ff[14+2*j+i] for j in range(7))/m[0] for i in (0,1)]
    field=ff[:14]+[v-star[i%2] for i,v in enumerate(ff[14:])]
    N=M([[v,w] for v,w in zip(field,clockwise(x))])
    phase_inverse=norm(cut(N,phase,range(2)).inv())
    # Interior forcing is propagated to the last panel. At that point even
    # with arbitrary forcing, the unknown homogeneous closing contribution
    # belongs to ker(G). Recover its two missing rows from that identity.
    seam=1+71*P
    full=norm(I-B*G)*seam
    z=iq*norm(L)*(full+(P+1)*norm(B))
    entrance=norm(K)*z+norm(B)
    time_angle=phase_inverse*(full+(P+1)*entrance)
    interior=P*entrance+71*P*(1+max(period_columns)*time_angle)
    cap=max(entrance,time_angle,interior).upper()
    coarse=cap
    # Keep the phase, physical and level subspaces oriented before taking
    # norms. At knot j, the exact total-period derivative with the entrance
    # held fixed is (j/72) times the autonomous field at that knot.
    frame=cut(N,phase,range(2)).inv()*cut(I,phase,range(28))
    extension=(I-B*G)*cut(I,range(28),rows)
    def sandwich(left,right):
        return (norm(left*(prefix[-1]-I)*right)+norm(left)*prefix_loss[-1]*norm(right)).upper()
    z=(iq*(norm(L*extension)*seam+sandwich(L,B))).upper()
    entrance=(norm(K)*z+norm(B)).upper()
    time_angle=(norm(frame*extension)*seam+sandwich(frame,K)*z+sandwich(frame,B)).upper()
    cap2=max(entrance,time_angle)
    P0=prefix[-1]-I
    Zr=exactU*L*extension;Zv=-exactU*L*P0*B
    dz=norm(exactU*L)*prefix_loss[-1]*norm(B)
    R=K*Zr;S=B+K*Zv
    ds=norm(K)*dz
    Cr=frame*(extension-P0*R);Cs=-frame*P0*S
    eCr=norm(frame)*prefix_loss[-1]*norm(R)
    eCs=norm(frame)*(prefix_loss[-1]*(norm(S)+ds)+norm(P0)*ds)
    ct_s=(norm(Cr)+eCr)*seam;ct_l=norm(Cs)+eCs
    ct=ct_s+ct_l
    cap_s=max(ct_s,norm(R)*seam).upper()
    cap_l=max(ct_l,norm(S)+ds).upper()
    cap3=max(ct,norm(R)*seam+norm(S)+ds).upper()
    for j in range(1,72):
        at=[v+A(0,a(score["rho"]).upper()) for v in X[j]]
        drift=[sum(m[l+1]*at[14+2*l+i] for l in range(7))/sum(m) for i in (0,1)]
        rhs=f(at[:14]+[v-drift[i%2] for i,v in enumerate(at[14:])],m,lam)
        recoil=[sum(m[l+1]*rhs[14+2*l+i] for l in range(7))/m[0] for i in (0,1)]
        field=rhs[:14]+[v+recoil[i%2] for i,v in enumerate(rhs[14:])]
        time_gain=A(j)/72*max(v.abs_upper() for v in field)
        interior=(norm(prefix[j]*K)+prefix_loss[j]*norm(K))*z
        interior+=norm(prefix[j]*B)+prefix_loss[j]*norm(B)+j*P+time_gain*time_angle
        cap2=max(cap2,interior.upper())
        projected=(norm(prefix[j]*R)+prefix_loss[j]*norm(R))*seam
        projected+=norm(prefix[j]*S)+prefix_loss[j]*norm(S)+true_caps[j]*ds+j*P+time_gain*ct
        cap3=max(cap3,projected.upper())
        cap_s=max(cap_s,((norm(prefix[j]*R)+prefix_loss[j]*norm(R))*seam+j*P+time_gain*ct_s).upper())
        cap_l=max(cap_l,(norm(prefix[j]*S)+prefix_loss[j]*norm(S)+true_caps[j]*ds+time_gain*ct_l).upper())
    cap=min(cap,cap2,cap3)
    assert cap.is_finite()
    out=dict(reduced_inverse=box(iq),partial_product=box(P),period_column=box(max(period_columns)),
             pivot_inverse=box(norm(B)),phase_inverse=box(phase_inverse),level_gradient=box(norm(G)),
             projection=box(norm(L)),basis=box(norm(K)),entrance=box(entrance),time_angle=box(time_angle),
             shooting_inverse=box(cap),coarse_inverse=box(coarse),seam_inverse=box(min(cap,cap_s)),
             level_inverse=box(min(cap,cap_l)),linear_predictor_sha=sha(tangent_file),exact_nominal_only=True)
    (ROOT/"nominal-inverse.json").write_text(json.dumps(out,indent=2))
    print("nominal caps",{k:float(A(v).upper()) for k,v in out.items() if k not in ("exact_nominal_only","linear_predictor_sha")},flush=True)
if __name__=="__main__":bounds()
