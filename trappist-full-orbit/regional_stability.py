"""Admit a whole shooting box using fresh scale columns and archived regional tapes."""
from metric_budget import *
from local_certificate import exact_lower
sys.path.append(str(REPLAY))
from legacy import Pieces,absU

def matrices(x,mm,planar):
    n=28 if planar else 14;idx=range(n);half=n//2
    def gram(i,j):
        if planar and i%2!=j%2:return A(0)
        if planar:i,j=i//2,j//2
        return (mm[1+i] if i==j else A(0))-mm[1+i]*mm[1+j]/sum(mm)
    omega=M([[gram(i,j-half) if i<half<=j else -gram(i-half,j) if j<half<=i else 0 for j in idx] for i in idx])
    I=identity(n);keep=[j for j in idx if j not in phase and (not planar or j not in omit)]
    S=cut(I,phase,idx);Z=cut(I,idx,keep)
    if planar:
        drift=[sum(mm[j+1]*x[14+2*j+i] for j in range(7))/sum(mm) for i in (0,1)]
        ff=f(x[:14]+[v-drift[i%2] for i,v in enumerate(x[14:])],mm,lam)
        recoil=[sum(mm[j+1]*ff[14+2*j+i] for j in range(7))/mm[0] for i in (0,1)]
        field=ff[:14]+[v+recoil[i%2] for i,v in enumerate(ff[14:])]
        N=M([[v,-t] for v,t in zip(field,clockwise(x))])
        G=N.transpose()*omega
        K=Z-cut(I,idx,omit)*cut(G,range(2),omit).inv()*G*Z
    else:
        N=M([[x[i+1],-x[i]] for i in range(0,28,2)])
        K=Z-N*(N.transpose()*omega*N).inv()*N.transpose()*omega*Z
    L=Z.transpose()*(I-N*(S*N).inv()*S)
    O=K.transpose()*omega*K
    assert not O.det().contains(0)
    return L,K,O

def load_columns():
    zero=ROOT/"extended-tapes";base=SCRATCH/"orbit-e36-day-20261127"
    archived=read(REPLAY/"assembly.json");assert sha(REPLAY/"assembly.json")==read(REPLAY/"crosscheck.json")["assembly_sha256"]
    planar=[];odd=[]
    ctrl=read(ROOT/"native-controls.json")
    def extended(mode,j):
        t=read(zero/f"{mode}-{j:02}.json")
        assert t["native_source"]==ctrl["source"] and t["center"]==score["center"] and t["rho"]==score["rho"]
        assert t["mass_halfwidth"]=="1e-19" and t["index"]==j and t["mode"]==mode
        col=list(map(A,t["column"]))
        if mode=="normal0":
            folder=SCRATCH/"orbit-e39-vertical-pilot"
            pins=pinned(folder/"matrix0.json",archived["pins"]["0"])["columns"]
            ref=pinned(folder/f"{j}.json",pins[str(j)])["odd"]
        else:
            pins=dict(score["per_panel"][0]["cols"])
            extra={0:"b82d7e786599274b21ebc0cba85fe721e1cd5d7fce5af4fd46cece7249eab225",
                   1:"e9ff5d9f214cdee170526b36f36ecc1dcbe35b0f86326c6a0b492c339b7955d2",
                   5:"e98f437fe487d31723f002bc9313bce1f1f3682853e26f58c4ffbbf1d4a352d9"}
            folder=SCRATCH/"orbit-e37-planar-jobq" if j in extra else base
            pins.update(extra)
            ref=pinned(folder/"cols"/f"00-{j:02}.json",pins[j])["derivative"]
        assert len(ref)==len(col) and all(v.overlaps(iv(w)) for v,w in zip(col,ref)),(mode,j)
        return col
    for k in range(72):
        if k==0:
            planar.append(M([extended("planar0",j) for j in range(28)]).transpose())
            odd.append(M([extended("normal0",j) for j in range(14) if j not in phase]).transpose())
        else:
            pc=dict(score["per_panel"][k]["cols"])
            planar.append(M([list(map(iv,pinned(base/"cols"/f"{k:02}-{j:02}.json",pc[j])["derivative"])) for j in range(28)]).transpose())
            folder=SCRATCH/("orbit-e40-vertical-hard-close" if k in (23,71) else "orbit-e41-vertical-sweep")
            col=pinned(folder/f"matrix{k}.json",archived["pins"][str(k)])["columns"]
            odd.append(M([list(map(iv,pinned(folder/f"p{k}-{j}.json",col[str(j)])["odd"])) for j in range(14) if j not in phase]).transpose())
    return planar,odd,archived

def trial_width(w,pl,odd,ass,mixed=False):
    ctx.prec=256
    cert=read(ROOT/"local-certificate.json");h2=A(cert["flow_second_bound"])
    rho=a(score["rho"]);noise=A(0,rho.upper());theta=noise
    mm=m[:];mm[3]+=A(0,w.upper())
    x=[[v if k==0 and j in phase else v+noise for j,v in enumerate(row)] for k,row in enumerate(X)]
    L,K,Omega=matrices(x[0],mm,True)
    vcharts=[matrices(xx,mm,False) for xx in x]
    deriv=[h2]*72
    if mixed:
        for k in range(72):
            tape=read(ROOT/"mixed-mass"/f"{k:02}.json")
            assert (tape["panel"],tape["center"],tape["mass_halfwidth"],tape["radius"])==(k,score["center"],"1e-19",score["rho"])
            deriv[k]=min(h2,A(tape["mixed_operator_upper"]))
    errors=[A(0,(v*w).upper()) for v in deriv]
    blocks=[v+M([[errors[k]]*28 for _ in range(28)]) if k else v for k,v in enumerate(pl)]
    blocks[-1]=M([rot(c,theta.cos(),theta.sin()) for c in blocks[-1].transpose().tolist()]).transpose()
    P=Pieces(blocks)
    audit=read(REPLAY/"disk-audit.json")
    s=pinned(REPLAY/"spectrum.json",audit["inputs"]["spectrum.json"])
    V=acb_mat([[zz(z) for z in row] for row in s["proposal"]["v"]])
    D=list(map(zz,s["proposal"]["c"]))
    left=V.inv()*acb_mat(L);right=acb_mat(K)*V
    diag=acb_mat([[z if i==j else 0 for j in range(24)] for i,z in enumerate(D)])
    E=left*acb_mat(P.P[-1])*right-diag+P.delta(left,right)
    U=absU(E);J=V.transpose().conjugate()*acb_mat(Omega)*V
    mins=[];maxs=[]
    for i in range(24):
        lo=A(0);hi=A(0)
        for j in range(24):
            c=J[i,j]*(D[j]-D[i].conjugate())
            e=sum(abs(J[i,k]).upper()*U[k,j]+U[k,i]*abs(J[k,j]).upper() for k in range(24))
            lo+=c.real.lower()-e if i==j else -abs(c).upper()-e
            hi+=c.real.upper()+e if i==j else abs(c).upper()+e
        mins.append(lo.lower());maxs.append(hi.upper())
    plow=min(mins);phigh=max(maxs)
    # Normal axial rotation acts identically on z and p_z. All destination
    # projections are reconstructed on the expanded knot boxes.
    vblocks=[vcharts[(k+1)%72][0]*(v+M([[errors[k]]*12 for _ in range(14)]) if k else v) for k,v in enumerate(odd)]
    VP=Pieces(vblocks);Q=VP.enclosure()
    frame=flat(ass["gate"]["frame"],12)
    J=vcharts[0][2]*Q
    H=frame.transpose()*(J+J.transpose())*frame
    vl=min((H[i,i]-sum(H[i,j].abs_upper() for j in range(12) if j!=i)).lower() for i in range(12))
    vh=max((H[i,i]+sum(H[i,j].abs_upper() for j in range(12) if j!=i)).upper() for i in range(12))
    frob=lambda b:sum(abs(v).upper()**2 for v in b.entries()).sqrt().upper()
    out=dict(width=box(w),planar_floor=box(plow),vertical_floor=box(vl))
    if min(plow,vl)>0:
        out["planar_power_cap"]=box((frob(V)*frob(V.inv())*(phigh/plow).sqrt()).upper())
        out["vertical_power_cap"]=box((frob(frame)*frob(frame.inv())*(vh/vl).sqrt()).upper())
    return out,min(plow,vl)>0

def check_metric(initial,mixed=False):
    assert 0<initial<=a("1e-19").upper()
    pl,odd,ass=load_columns();trials=[]
    for i in range(12):
        w=(initial/(100**i)).lower()
        out,ok=trial_width(w,pl,odd,ass,mixed);trials.append(out)
        print("regional stability",float(w),out["planar_floor"][:28],out["vertical_floor"][:28],ok,flush=True)
        if ok:
            dest=ROOT/("regional-metric-mixed.json" if mixed else "regional-metric.json")
            dest.write_text(json.dumps(dict(mass_halfwidth=str(exact_lower(w)),trials=trials,
                 center=score["center"],native_controls=sha(ROOT/"native-controls.json"),
                 tapes={p.name:sha(p) for p in sorted((ROOT/"extended-tapes").glob("*0-*.json"))}),indent=2));return
        if i and abs(A(out["planar_floor"])-A(trials[-2]["planar_floor"]))<a("1e-25") and not A(out["planar_floor"])>0:break
    (ROOT/("regional-metric-mixed-failure.json" if mixed else "regional-metric-failure.json")).write_text(json.dumps(trials,indent=2))

def combine():
    roots=[(exact_lower(A(c["width"])),p) for p in ROOT.glob("bordered-regional*.json") for c in read(p)["uniform_existence"]]
    assert roots,"no regional shooting cell"
    exist,root_file=max(roots)
    stable=[(F(read(p)["mass_halfwidth"]),p) for p in (ROOT/"regional-metric.json",ROOT/"regional-metric-mixed.json") if p.exists()]
    _,metric_file=max(stable)
    met=read(metric_file)
    assert met["center"]==score["center"] and met["native_controls"]==sha(ROOT/"native-controls.json")
    assert all(A(met["trials"][-1][key])>0 for key in ("planar_floor","vertical_floor"))
    half=min(exist,F(met["mass_halfwidth"]));w=a(half)
    # A reduced root at this mass lies strictly inside the E36 knot boxes.
    # Bound the exact closing segment in the final omitted rows.
    anchor=read(ROOT/"local-certificate.json");h1=A(anchor["flow_first_bound"])
    rad=a(score["rho"])*(1+3*h1)
    xx=[v+A(0,rad.upper()) for v in X[0]];mm=m[:];mm[3]+=A(0,w.upper())
    minor=cut(gradients(xx,mm),range(2),omit).det();assert not minor.contains(0)
    center=F(13073,10**9)
    result=dict(mass_center=str(center),mass_halfwidth=str(half),mass_interval=[str(center-half),str(center+half)],
                omitted_minor=box(minor),root_certificate=sha(root_file),metric_certificate=sha(metric_file),
                root_file=root_file.name,metric_file=metric_file.name,center=score["center"],panels=72)
    (ROOT/"regional-certificate.json").write_text(json.dumps(result,indent=2))
    print("joined regional certificate",float(w),flush=True)
if __name__=="__main__":
    if len(sys.argv)>=2:check_metric(a(sys.argv[1]).lower(),"--mixed" in sys.argv[2:])
    else:combine()
