"""Uniform physical panel Jacobian error from validated point matrices and a complex disk."""
from family_columns import nodes_for, column_folder
from spectral_seam import *
from verify_record import nodal_cheb_norm,mixed_solver_control,monomial_remainder_bounds
import math
import os

def cardinal_values(z,nodes):
    if z in nodes:return [A(int(t==z)) for t in nodes]
    return [a(math.prod((z-w)/(t-w) for w in nodes if w!=t)) for t in nodes]

def lebesgue(W):
    # For every sign choice the signed cardinal sum is a trigonometric
    # polynomial in theta of degree n-1. Bernstein bounds its derivative
    # by (n-1) times the supremum over all theta and signs.
    n=W.nrows();N=16*n
    cosines=[(A.pi()*j/N).cos() for j in range(2*N)]
    D=M([[cosines[(i*j)%(2*N)] for j in range(n)] for i in range(N+1)])
    grid=max(sum(v.abs_upper() for v in row).upper() for row in (D*W).tolist())
    return (grid/(1-(n-1)*A.pi()/(2*N))).upper()

def derivative_disk(k,b,h,filename=None):
    assert h>0 and abs(b)+h<=1
    cover=read(ROOT/"domain-cover"/f"{k:02}.json")
    if filename is None:
        cell,=[c for c in cover["cells"] if abs(F(c["center"])-b)+h<=F(c["halfwidth"])]
        filename=cell["file"];assert sha(ROOT/"complex-domains"/filename)==cell["sha"]
    assert Path(filename).name==filename
    path=ROOT/"complex-domains"/filename;disk=read(path)
    assert disk["polynomial"]==cover["polynomial"]==sha(ROOT/"family-polynomial.json") and disk["panel"]==k
    assert disk["controls"]==sha(ROOT/"complex-controls.json") and disk["graph"]==sha(ROOT/"adm-3.graph")
    assert disk["spatial_dimension"]==3 and len(disk["row_bounds"])==42
    # Do not apply a real-only enclosure as a complex interpolation disk.
    assert disk["scope"].startswith("Seam rows only on the entire complex disk")
    outer=F(disk["outer"])-abs(F(disk["center"])-b);assert outer>h
    return path,disk,outer

def real_jet_error(k,b,h,n,rad,mode,filename):
    assert Path(filename).name==filename and mode in ("planar","normal")
    path=ROOT/"real-jet-bounds"/filename;d=read(path);R=F(d["outer"]);eta=F(d["unknown_perturbation"])
    assert d["scope"]=="Real mass cell and independent complex shooting perturbations"
    assert R>0 and abs(F(d["center"])-b)+h<=R and eta>rad
    dim=d["spatial_dimension"]
    assert d["panel"]==k and d["degree"]==n and (dim==3 or (dim==2 and mode=="planar"))
    assert d["polynomial"]==sha(ROOT/"family-polynomial.json") and d["controls"]==sha(ROOT/"complex-controls.json")
    assert d["graph"]==sha(ROOT/f"adm-{dim}.graph") and len(d["highest_residual_coefficient"])==14*dim
    factor=nodal_cheb_norm(tuple(nodes_for(n)))*(h/R)**n/(eta-rad)
    caps=[(a(factor)*A(value)).upper() for i,value in enumerate(d["highest_residual_coefficient"])
          if dim==2 or (i%3!=2)==(mode=="planar")]
    return path,caps

def measure(k,mode,n,radius,order,steps,center="0",half="1",diskfile=None,realjet=None,mixed=False,quotient=False):
    ctx.prec=256;b,h=F(center),F(half);rad=F(radius)
    dp,disk,outer=derivative_disk(k,b,h,diskfile)
    poly=sha(ROOT/"family-polynomial.json");ctrl=sha(ROOT/"column-controls.json")
    eta=F(disk["unknown_perturbation"]);assert 0<rad<eta
    nodes,W,factor=weights(n,outer/h,nodes_for(n));L=lebesgue(W)
    assert mode in ("planar","normal")
    planar=mode=="planar";sources=[];blocks=[]
    base=nodes_for(13);d=28 if planar else 14;cols=d+2 if planar else d
    for i,t in enumerate(base):
        path=ROOT/("node-models" if planar else "normal-models")/f"{i:02}.json"
        doc=read(path);sources.append(sha(path))
        assert doc["node_sha"]==sha(ROOT/"family-nodes"/f"{i:02}.json")
        block=[list(map(a,row)) for row in doc["matrix"][k]]
        if planar:
            for j,row in enumerate(block):
                row.extend([a(doc["time"][k][j]),a(doc["angle"][j]) if k==71 else A(0)])
        blocks.append(M(block))
    folder=column_folder(k,n,mode,radius,order,steps,b,h,mixed)
    pins=[];mid=[];radii=[A(0)]*d;point=[A(0)]*d
    for j,z in enumerate(nodes):
        s=b+h*z;path=folder/f"{j:03}.json";rec=read(path);pins.append(sha(path))
        assert ("mixed_control" in rec)==mixed
        if mixed:assert rec["mixed_control"]==mixed_solver_control()
        if "odd_graph_control" in rec:
            assert mode=="normal" and rec["odd_graph_control"]==sha(ROOT/"odd-graph-controls.json")
        if "directed_control" in rec:assert rec["directed_control"]==sha(ROOT/"directed-arithmetic-controls.json")
        assert (rec["panel"],rec["index"],rec["n"],F(rec["normalized_mass"]),rec["mode"],F(rec["state_radius"]),rec["polynomial"],rec["controls"],rec["order"],rec["steps"])==(k,j,n,s,mode,rad,poly,ctrl,order,steps)
        mat=M([list(map(A,col)) for col in rec["columns"]]).transpose()
        err=mat-sum((w*t for w,t in zip(cardinal_values(s,base),blocks)),M(d,cols))
        for i,row in enumerate(err.tolist()):
            radii[i]=max(radii[i],sum(v.rad() for v in row).upper())
            point[i]=max(point[i],sum(v.abs_upper() for v in row).upper())
        mid.append([v.mid() for v in err.entries()])
    coef=(W*M(mid)).tolist()
    rows=[i for i in range(42) if (i%3!=2)==planar]
    # Hold any real tube offset fixed. In a complex direction with infinity
    # norm <= 1, Cauchy's derivative estimate uses one disk of radius eta-rad.
    # This bounds the entire row functional, including period and angle.
    # The destination in the complex residual has zero unknown derivative.
    # With at least 13 samples the degree-12 model is reproduced exactly.
    rem=[(a(factor/(eta-rad))*A(disk["row_bounds"][i])).upper() for i in rows]
    if realjet is not None:
        jetpath,jet_cap=real_jet_error(k,b,h,n,rad,mode,realjet)
        rem=[min(v,w) for v,w in zip(rem,jet_cap)]
    model_tail=[A(0)]*d
    if n<13:
        # In local coordinates s=b+h*z the first n powers are reproduced by
        # interpolation. The remaining polynomial and its interpolant are
        # bounded separately on the real cell by (1+Lebesgue)*sum |c_j|.
        from family_inverse import cardinal
        powers=cardinal(base)
        if quotient:factors=monomial_remainder_bounds(tuple(nodes),12)
        global_high=[sum((w*block for w,block in zip(row,blocks)),M(d,cols)) for row in powers[n:]]
        for j in range(n,13):
            local=sum((a(math.comb(i,j)*b**(i-j)*h**j)*global_high[i-n] for i in range(j,13)),M(d,cols))
            for i,row in enumerate(local.tolist()):
                size=sum(v.abs_upper() for v in row)
                model_tail[i]+=min(1+L,a(factors[j-n]))*size if quotient else size
        model_tail=[(v if quotient else (1+L)*v).upper() for v in model_tail]
    result=[]
    for i in range(d):
        signed=sum(v.abs_upper() for row in coef for v in row[i*cols:(i+1)*cols])
        result.append((min(signed+L*radii[i],L*point[i])+rem[i]+model_tail[i]).upper())
    out=dict(panel=k,mode=mode,normalized_interval=list(map(str,(b-h,b+h))),state_radius=str(rad),
             row_error=list(map(box,result)),uniform_error=box(max(result)),max_point_error=box(max(point)),
             max_remainder=box(max(rem)),lebesgue_upper=box(L),disk=sha(dp),disk_file=dp.name,
             effective_disk_radius=str(outer),polynomial=poly,models=sources,tapes=pins)
    if n<13:out["model_interpolation_remainder"]=list(map(box,model_tail))
    name="bound.json"
    if realjet is not None:
        pin=sha(jetpath);name=f"bound-real-{pin[:16]}.json"
        out.update(real_jet_file=realjet,real_jet=pin,real_interpolation_error=list(map(box,jet_cap)))
    if quotient and n<13:
        out["model_monomial_remainder_bounds"]=list(map(str,factors))
        name=name[:-5]+"-quotient.json"
    dst=folder/name;tmp=folder/f"bound-{os.getpid()}.tmp";tmp.write_text(json.dumps(out,indent=1));tmp.replace(dst)
    print(k,mode,n,"nodes",float(max(point)),"remainder",float(max(rem)),"uniform physical error",float(max(result)),flush=True)
    return dst

def replay_short_grids(first,stop,mode):
    assert 0<=first<stop<=72 and mode in ("planar","normal")
    for k in range(first,stop):
        for f in sorted((ROOT/"family-columns").glob(f"{mode}-*/{k:02}/bound*.json")):
            if f.stem.endswith("-quotient") or f.with_name(f.stem+"-quotient.json").exists():continue
            d=read(f);n=len(d["tapes"])
            if n>=13:continue
            sample=read(f.parent/"000.json");l,u=map(F,d["normalized_interval"])
            assert d["panel"]==k and sample["n"]==n and d["mode"]==mode and F(d["state_radius"])==F("1e-16")
            measure(k,mode,n,"1e-16",sample["order"],sample["steps"],str((l+u)/2),str((u-l)/2),
                    d["disk_file"],d.get("real_jet_file"),"mixed_control" in sample,quotient=True)

if __name__=="__main__" and sys.argv[1:2]==["--replay-short"]:
    replay_short_grids(int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
elif __name__=="__main__":
    jet=next((v.split("=",1)[1] for v in sys.argv[7:] if v.startswith("--real-jet=")),None)
    measure(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),sys.argv[4],*map(int,sys.argv[5:7]),
            *[v for v in sys.argv[7:] if not v.startswith("--")],realjet=jet,mixed="--mixed" in sys.argv[7:],
            quotient="--model-quotient" in sys.argv[7:])
