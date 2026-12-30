"""Uniform component of the full-orbit continuation anchored at the E36 root."""
from metric_budget import *

def exact_lower(v):
    n,e=v.lower().man_exp()
    return F(int(n))*F(2)**int(e)

def run():
    ctx.prec=256
    columns=[];min_star=A(100);min_pair=A(100)
    for k in range(72):
        t=read(ROOT/"nominal-domains"/f"{k:02}.json")
        assert (t["panel"],t["center"],t["radius"])==(k,score["center"],score["rho"])
        assert A(t["min_star"])>a(".8") and A(t["min_planet_pair"])>a(".18")
        assert A(t["max_w"])<2 and A(t["max_q"])<10
        columns.append(list(map(A,t["mass_column"])))
        min_star=min(min_star,A(t["min_star"]).lower());min_pair=min(min_pair,A(t["min_planet_pair"]).lower())
    assert sum(m[1:])+a("1e-9")<a(".00025") and T+a("1e-9")+a(score["rho"])<72*a("2.11")
    # Max over spatial Euclidean norms of the 7 heliocentric positions and
    # 7 scaled barycentric momenta. The real ODE tube has radius .005.
    eta=a(".005");cr=1/A(128);planet=a(".00025")+cr
    rel=2*(eta+cr)/a(".18")
    ir=1/(a(".18")*(1-2*rel-rel**2).sqrt())
    normal=(1+rel)/(1-2*rel-rel**2).sqrt()
    vel=2+eta+cr;assert planet*vel<vel and ir<8 and normal<a("1.5")
    U=(1+planet)*ir
    dotn=normal*vel
    b=26*vel**2+2*dotn**2
    vec_bound=2*vel*(1+normal**2)*dotn
    pn_p=(1+planet)*ir**2*(normal*(b/4+2*U)+vec_bound/2)
    pn_v=2*(vel**3/2+(1+planet)*ir*(26*vel+2*normal*dotn)/4)
    pn=lam*max(pn_p,pn_v)
    assert pn<a(".001") and max(2*vel,(1+planet)*ir**2*normal)+pn<128
    # Cauchy on a 1/256 disc for one direction, or two independent such
    # discs for the mixed derivative. The Newtonian position derivative on
    # the real tube uses the Euclidean norm 2/r^3 of the tidal tensor.
    star=min_star-eta;pair=min_pair-2*eta;sm=sum(m[1:])+a("1e-9")
    state_lip=max(1+sm,2/star**3+4*sm/pair**3)+256*pn
    mass_lip=max(vel,1/pair**2)+256*pn
    assert state_lip<5 and mass_lip<36
    f_bound=max(2*vel,1/star**2+a(".00025")/pair**2)+pn
    assert a("2.11")*5<11 and a("2.11")*36+f_bound/72<80
    # Each field argument is (state,variation of planet d mass). Time scales
    # the field linearly, generating two extra product-rule terms.
    assert a("2.11")*128*256**2+2*(5+36)/72<20000000
    # Differentiate Newtonian gravity explicitly. For |h|,|k| <= 1,
    # |D2(r/|r|^3)[h,k]| <= 24/|r|^4. Planet-pair displacements have
    # direction norm at most 2. Only the one varying mass gives mixed terms.
    f2=max(A(2),24/star**4+96*sm/pair**4+8/pair**3)+256**2*pn
    tcap=(T+a(score["rho"])+a("1e-9")).upper()/72
    a1=tcap*state_lip;forcing=tcap*mass_lip+f_bound/72
    a2=tcap*f2+2*(state_lip+mass_lip)/72
    scale=6+forcing/a1;growth=a1.exp()
    trajectory=scale*growth
    domain=a("1e-9")
    assert trajectory*domain<eta
    hess=32*growth+a2*scale**2*growth*(growth-1)/a1
    h1=(20*trajectory+1).upper();h2=(20*hess+100*trajectory**2).upper()
    assert h1<20000000 and h2<a("4e19")
    # Check the analytic H,J chart separately in raw proxy coordinates.
    ph=A(0,a(".0001").upper());pert=acb(ph,ph)
    xx=[acb(v+A(0,(domain+a(score["rho"])).upper()))+pert for v in X[0]]
    mm=list(map(acb,m));mm[3]+=acb(A(0,domain.upper()))+pert
    levels=max(abs(v).upper() for v in invariants(xx,mm))
    h1=max(h1,(levels*10000).upper());h2=max(h2,(levels*20000**2).upper())
    inv=read(ROOT/"nominal-inverse.json");metric=read(ROOT/"metric-budget.json")
    sharper="--sharpen" in sys.argv
    if sharper:
        score2=read(ROOT/"bordered-score.json");assert score2["pass_at_nominal"]
        for key in ("shooting_inverse","seam_inverse","level_inverse"):
            if A(score2[key])<A(inv[key]):inv[key]=score2[key]
    B=A(inv["shooting_inverse"]);P=A(inv["partial_product"]);V=A(metric["vertical_product"])
    C=A(metric["chart_cap"]);chart_r=A(metric["chart_radius"]);tol=A(metric["entry_budget"])
    chart_lip=2*C/chart_r
    odd_lip=chart_lip*h1+C*h2
    p_lip=C*C*144*P**2*h2+2*C*P*chart_lip
    v_lip=144*V**2*odd_lip
    def best_budget(which,matrix_lip):
        options=metric["budgets"][which]
        def radius(item):return min(A(item["form"])/chart_lip,A(item["matrix"])/matrix_lip).lower()
        choice=max(options,key=radius)
        assert A(choice["metric_floor"])>0
        return radius(choice),choice
    pr,pbudget=best_budget("planar",p_lip)
    vr,vbudget=best_budget("vertical",v_lip)
    # The chart includes both reduced two-forms. Keeping the cell inside every
    # strict metric and Duhamel bound avoids splitting the central interval.
    r0=min(domain,chart_r/2,1/(144*P*h2),1/(144*V*odd_lip),
           pr,vr,1/(2*B*h2))
    r=a(exact_lower(r0*a(".99")))
    q=B*h2*r
    action=pinned(ROOT/"nominal-linear-predictor.json",inv["linear_predictor_sha"])
    pred=pinned(ROOT/"predictor.json",action["predictor_sha"])
    assert action["center"]==score["center"]
    errors=[]
    for k in range(72):
        col=[A(v)+w for v,w in zip(action["linear_action"][k],columns[k])]
        if sharper:
            direct=read(ROOT/"extended-tapes"/f"tangent-{k:02}.json")
            assert direct["predictor_sha"]==action["predictor_sha"]
            col=[v.intersection(A(w)) for v,w in zip(col,direct["column"])]
        errors.extend(col[j].abs_upper() for j in (rows if k==71 else range(28)))
    seam_error=max(errors)
    level_error=max(A(v).abs_upper() for v in action["level_action"])
    tangent_size=max(vmax([[a(v) for v in row] for row in pred["knot_slope"]]),
                     abs(a(pred["period_slope"])),abs(a(pred["angle_slope"])))
    sensitivity=min(B*h1,tangent_size+A(inv["seam_inverse"])*seam_error+A(inv["level_inverse"])*level_error).upper()
    room=(1-q)*r
    half=exact_lower(a(".99")*min(r,2*room/(sensitivity+(sensitivity**2+2*B*h2*room).sqrt())))
    width=a(half)
    center_defect=sensitivity*width+B*h2*width**2/2
    assert 0<width<r<domain and center_defect+q*r<r
    assert 72*P*h2*r<a(".5") and 72*V*odd_lip*r<a(".5")
    for budget,lip in ((pbudget,p_lip),(vbudget,v_lip)):
        assert lip*r<A(budget["matrix"]) and chart_lip*r<A(budget["form"])
    # The rotated end and the entrance now both lie in this common box. The
    # interval determinant encloses every matrix of mean H,J gradients on
    # their segment, so the two remaining defects vanish simultaneously.
    xx=[v+A(0,(a(score["rho"])+(h1+1)*r).upper()) for v in X[0]]
    mm=m[:];mm[3]+=A(0,width.upper())
    minor=cut(gradients(xx,mm),[0,1],omit).det()
    assert not minor.contains(0)
    center=F(13073,10**9)
    out=dict(mass_center=str(center),mass_halfwidth=str(half),halfwidth_display=box(width),
             mass_interval=[str(center-half),str(center+half)],radius=box(r),contraction=box(q),
             mass_linear_response=box(sensitivity),affine_tangent_seam_error=box(seam_error),
             flow_first_bound=box(h1),flow_second_bound=box(h2),
             affine_tangent_level_error=box(level_error),inward_slack=box(r-center_defect-q*r),omitted_gradient_minor=box(minor),
             planar_return_change=box(p_lip*r),vertical_return_change=box(v_lip*r),
             form_change=box(chart_lip*r),planar_budget=pbudget,vertical_budget=vbudget,distinct_panels=72,
             nominal_inverse_sha=sha(ROOT/"nominal-inverse.json"),metric_budget_sha=sha(ROOT/"metric-budget.json"),
             program_hashes={name:sha(ROOT/name) for name in ("closure.py","endpoint.py","domains.py","nominal_inverse.py",
                             "metric_budget.py","local_certificate.py")},kernel_hash=sha(OLD/"pilot31.py"),
             domain_hashes=[sha(ROOT/"nominal-domains"/f"{k:02}.json") for k in range(72)])
    if sharper:out["direct_bordered_score_sha"]=sha(ROOT/"bordered-score.json")
    (ROOT/("local-refined.json" if sharper else "local-certificate.json")).write_text(json.dumps(out,indent=2))
    print("uniform central interval halfwidth",float(width),"radius",float(r),"q",float(q),flush=True)

if __name__=="__main__":run()
