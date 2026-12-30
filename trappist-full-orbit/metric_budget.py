"""Robust planar and vertical metric budgets and chart variation at all knots."""
from nominal_inverse import *

def flat(t,n):
    return M([[iv(v) for v in t[i:i+n]] for i in range(0,len(t),n)])

def chart_bounds(radius):
    # Holomorphic rational charts on a polydisc centered at the unknown exact
    # nominal knot. Rectangles cover all complex directions simultaneously.
    noise=A(0,radius.upper());pert=acb(noise,noise)
    mm=list(map(acb,m));mm[3]+=pert
    def gram(i,j):
        return (mm[1+i] if i==j else 0)-mm[1+i]*mm[1+j]/sum(mm)
    total=A(1)
    for k in range(72):
        x=[acb(v+A(0,a(score["rho"]).upper()))+pert for v in X[k]]
        for planar in ([False,True] if k==0 else [False]):
            n=28 if planar else 14;b=n//2
            def g(i,j):
                if planar:return gram(i//2,j//2) if i%2==j%2 else 0
                return gram(i,j)
            J=acb_mat([[g(i,j-b) if i<b<=j else -g(i-b,j) if j<b<=i else 0 for j in range(n)] for i in range(n)])
            if planar:
                drift=[sum(mm[j+1]*x[14+2*j+d] for j in range(7))/sum(mm) for d in (0,1)]
                ff=f(x[:14]+[v-drift[i%2] for i,v in enumerate(x[14:])],mm,lam)
                st=[-sum(mm[j+1]*ff[14+2*j+d] for j in range(7))/mm[0] for d in (0,1)]
                field=ff[:14]+[v-st[i%2] for i,v in enumerate(ff[14:])]
                N=acb_mat([[p,-q] for p,q in zip(field,clockwise(x))])
            else:N=acb_mat([[x[i+1],-x[i]] for i in range(0,28,2)])
            def select(B,ii,jj):return acb_mat([[B[i,j] for j in jj] for i in ii])
            I=acb_mat(identity(n));idx=range(n)
            keep=[j for j in idx if j not in phase and (not planar or j not in omit)]
            L=select(I-N*select(N,phase,[0,1]).inv()*select(I,phase,idx),keep,idx)
            Z=select(I,idx,keep)
            if planar:
                G=N.transpose()*J
                K=Z-select(I,idx,omit)*select(G,[0,1],omit).inv()*G*Z
            else:K=Z-N*(N.transpose()*J*N).inv()*N.transpose()*J*Z
            O=K.transpose()*J*K
            total=max(total,norm(L),norm(K),norm(O))
    assert total.is_finite()
    return total

def metric_slack(eps,form_eps,sp,qc,ass):
    V=acb_mat([[zz(z) for z in row] for row in sp["proposal"]["v"]])
    Vstar=V.transpose().conjugate()
    err=A(0,form_eps.upper())
    O=M([[iv(z)+err for z in row] for row in qc["omega"]])
    J=Vstar*acb_mat(O)*V
    D=list(map(zz,sp["proposal"]["c"]))
    # An entrywise matrix perturbation <= eps has infinity norm <= 24 eps.
    extra=norm(V.inv())*24*eps*norm(V)
    U=[[A(tuple(z[1]))+extra for z in row] for row in sp["abs_defect"]]
    low=[];upper=[]
    for i in range(24):
        lower=A(0);high=A(0)
        for j in range(24):
            c=J[i,j]*(D[j]-D[i].conjugate())
            r=sum(abs(J[i,k]).upper()*U[k][j]+U[k][i]*abs(J[k,j]).upper() for k in range(24))
            lower+=c.real.lower()-r if i==j else -abs(c).upper()-r
            high+=c.real.upper()+r if i==j else abs(c).upper()+r
        low.append(lower.lower());upper.append(high.upper())
    O=flat(ass["omega"],12);Q=flat(ass["methods"][ass["chosen"]]["matrix"],12)
    O+=M([[err]*12 for _ in range(12)])
    Q+=M([[A(0,eps.upper())]*12 for _ in range(12)])
    frame=flat(ass["gate"]["frame"],12)
    assert not frame.det().contains(0)
    poly=M(12,12)
    for j,c in enumerate(ass["gate"]["coefficients"]):poly+=c*(Q**(j+1))
    val=O*poly;metric=frame.transpose()*(val+val.transpose())*frame
    vlow=min((metric[i,i]-sum(abs(metric[i,j]).upper() for j in range(12) if j!=i)).lower() for i in range(12))
    vupper=max((metric[i,i]+sum(abs(metric[i,j]).upper() for j in range(12) if j!=i)).upper() for i in range(12))
    def cap(frame,l,h):
        if not l>0:return None
        frob=lambda mat:sum(v.abs_upper()**2 if isinstance(v,A) else abs(v).upper()**2 for v in mat.entries()).sqrt().upper()
        return (frob(frame)*frob(frame.inv())*(h/l).sqrt()).upper()
    return min(low),vlow,cap(V,min(low),max(upper)),cap(frame,vlow,vupper)

def run():
    ctx.prec=256
    radius=a("1e-9");chart_cap=chart_bounds(radius)
    for sz in ("1e-8","1e-7","1e-6","1e-5"):
        candidate=a(sz)
        try:trial_cap=chart_bounds(candidate)
        except (AssertionError,ZeroDivisionError,ValueError):break
        if trial_cap>2*chart_cap:break
        radius=candidate;chart_cap=trial_cap
    audit=read(REPLAY/"disk-audit.json")
    sp=pinned(REPLAY/"spectrum.json",audit["inputs"]["spectrum.json"])
    qc=pinned(ROOT/"inputs/quotient-chart.json",audit["inputs"]["quotient-chart.json"])
    cross=read(REPLAY/"crosscheck.json")
    assert cross["isolated"] and cross["dimension"]==12
    ass=pinned(REPLAY/"assembly.json",cross["assembly_sha256"])
    assert ass["gate"]["coefficients"]==[1,0,0]
    eps=a("1e-16")
    plow,vlow,*_=metric_slack(eps,eps,sp,qc,ass)
    assert min(plow,vlow)>0
    for power in range(15,4,-1):
        trial=a(F(1,10**power))
        p1,v1,*_=metric_slack(trial,trial,sp,qc,ass)
        if min(p1,v1)<=0:break
        eps=trial;plow=p1;vlow=v1
    budgets={"planar":[],"vertical":[]}
    for form_eps in (eps,min(eps,a("1e-16"))):
        trial=eps
        while trial<a(".1"):
            p1,v1,pc,vc=metric_slack(trial,form_eps,sp,qc,ass)
            for name,l,c in (("planar",p1,pc),("vertical",v1,vc)):
                if l>0:budgets[name].append(dict(form=box(form_eps),matrix=box(trial),metric_floor=box(l),
                                                uniform_euclidean_power_bound=box(c)))
            if max(p1,v1)<=0:break
            trial*=10
    # Duhamel bound on nominal contiguous chart-to-chart vertical products.
    blocks=[];errors=[];P=[identity(12)]
    for k in range(72):
        folder="orbit-e39-vertical-pilot" if k==0 else "orbit-e40-vertical-hard-close" if k in (23,71) else "orbit-e41-vertical-sweep"
        t=pinned(SCRATCH/folder/f"matrix{k}.json",ass["pins"][str(k)])
        A0=flat(t["matrix"],12);mid=M([[v.mid() for v in r] for r in A0.tolist()])
        errors.append(norm(A0-mid));blocks.append(mid)
    ctx.prec=896
    for mid in blocks:P.append(mid*P[-1])
    Pi=[p.inv() for p in P];caps=[A(1)]
    for j in range(1,73):
        seg=[norm(P[j]*Pi[i]) for i in range(j+1)]
        caps.append((max(seg)+sum(seg[i+1]*errors[i]*caps[i] for i in range(j))).upper())
    assert max(caps).is_finite()
    out=dict(entry_budget=box(eps),planar_metric_floor=box(plow),vertical_metric_floor=box(vlow),
             chart_radius=box(radius),chart_cap=box(chart_cap),vertical_product=box(max(caps)),
             budgets=budgets,assembly_sha=sha(REPLAY/"assembly.json"),spectrum_sha=sha(REPLAY/"spectrum.json"))
    (ROOT/"metric-budget.json").write_text(json.dumps(out,indent=2))
    print("metric budgets",float(eps),"chart",float(chart_cap),"product",float(max(caps)),flush=True)
if __name__=="__main__":run()
