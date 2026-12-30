"""Apply the mass-dependent shooting inverse to signed seam and level defects."""
from node_inverse import *
from lobatto_bound import interpolation_norm

def signed_peak(states,scalars):
    upper=A(0);best=A(-1);location=None
    def inspect(values,panel):
        nonlocal upper,best,location
        for i,v in enumerate(values):
            upper=max(upper,v.abs_upper());lower=v.abs_lower()
            if lower>best:
                best=lower;location=dict(panel=panel,coordinate=(("period","axial_angle")[i] if panel is None else i),
                                         signed_newton_step=box(v),absolute_lower=box(lower))
    for k,v in enumerate(states):inspect(v.entries(),k)
    inspect(scalars,None)
    return upper,location

class Forcing:
    def __init__(self,rec,b,h,trim=None):
        self.b=a(b);self.h=a(h)
        coef=[list(map(A,row)) for row in rec["signed_chebyshev"]]
        rest=list(map(A,rec["remainder"]));assert len(rest)==len(coef[0])
        self.mid=[vec([v.mid() for v in row]) for row in coef]
        uncertainty=[(t+sum(row[i].rad() for row in coef)).upper() for i,t in enumerate(rest)]
        omitted=[A(0)]*len(rest)
        if trim is not None:
            # On the real interval |T_j| <= 1. Charge the discarded exact
            # midpoint coefficients to the physical error before taking a
            # complex norm of the shorter polynomial.
            while len(self.mid)>1:
                tail=[(e+v.abs_upper()).upper() for e,v in zip(omitted,self.mid[-1].entries())]
                if max(tail)>trim:break
                omitted=tail;self.mid.pop()
        self.trimmed=max(omitted)
        self.error=max((t+e).upper() for t,e in zip(uncertainty,omitted))
        self.complex_cap=max(sum((v.abs_upper()*(A(2)**j+A(2)**(-j))/2 for j,v in enumerate(column)),A(0)).upper()
                             for column in zip(*[v.entries() for v in self.mid]))
    def at(self,s):
        z=(s-self.b)/self.h
        a0=M(self.mid[0].nrows(),1);b0=M(self.mid[0].nrows(),1)
        for v in reversed(self.mid[1:]):a0,b0=v+2*z*a0-b0,a0
        return self.mid[0]+z*a0-b0

def load_forcing(panels,center,half,trim=False):
    poly=sha(ROOT/"family-polynomial.json");sources=[];terms={}
    for k in panels:
        path=ROOT/"signed-cover"/f"{k:02}.json";cover=read(path)
        assert cover["polynomial"]==poly and cover["panel"]==k
        cell,=[c for c in cover["cells"] if F(c["center"])-F(c["halfwidth"])<=center-half and center+half<=F(c["center"])+F(c["halfwidth"])]
        f=ROOT/"spectral-seams"/cell["file"];d=read(f);assert sha(f)==cell["sha"] and d["panel"]==k
        b,h=F(cell["center"]),F(cell["halfwidth"]);assert list(map(F,d["normalized_interval"]))==[b-h,b+h]
        terms[k]=Forcing(d,b,h,a("1e-30") if trim else None);sources.append([k,sha(path),sha(f)])
    level=ROOT/"family-levels.json";lev=read(level)
    assert lev["polynomial"]==poly and lev["target_levels"]==read(ROOT/"tight-nominal-root.json")["level_intervals"]
    terms[72]=Forcing(lev,F(0),F(1),a("1e-28") if trim else None);sources.append([72,sha(level)])
    return terms,sources

class ShootingSolve:
    def __init__(self,pins):
        self.models=[];self.nodes=[]
        self.head=M(28,28)
        for j,i in enumerate(free):self.head[i,j]=1
        self.head[0,26]=1
        for j,pin in enumerate(pins):
            path=ROOT/"node-models"/f"{j:02}.json";model=read(path);assert sha(path)==pin
            ref=ROOT/"family-nodes"/f"{j:02}.json";assert model["node_sha"]==sha(ref)
            self.nodes.append(a(read(ref)["normalized_mass"]))
            blocks=[]
            for k in range(72):
                blocks.append(M([list(map(a,row))+[a(model["time"][k][i]),a(model["angle"][i]) if k==71 else A(0)]
                                 for i,row in enumerate(model["matrix"][k])]))
            blocks.append(M([list(map(a,row)) for row in model["levels"]]));self.models.append(blocks)
    def eliminate(self,s,values):
        w=[]
        for j,t in enumerate(self.nodes):
            v=A(1)
            for i,z in enumerate(self.nodes):
                if i!=j:v*=(s-z)/(t-z)
            w.append(v)
        def matrix(k):
            blocks=[v[k] for v in self.models]
            return sum((v*b for v,b in zip(w,blocks)),M(blocks[0].nrows(),blocks[0].ncols()))
        basis=[self.head];forcing=[M(28,1)]
        for k in range(72):
            block=matrix(k);state=cut(block,idx,idx)
            d=state*basis[-1]
            for i in idx:
                d[i,25]+=block[i,28];d[i,27]+=block[i,29]
            basis.append(d)
            v=state*forcing[-1]
            if k in values:v+=values[k]
            forcing.append(v)
        boundary=M(cut(basis[-1]-self.head,rows,idx).tolist()+(matrix(72)*self.head).tolist())
        return basis,forcing,boundary
    def point(self,s,terms,green=None):
        values={k:term.at(s) for k,term in terms.items()}
        if green is None:return self.solve_values(s,values)
        # At an exact real Lobatto abscissa each polynomial evaluation has
        # a small rounding interval. Apply the global real inverse bound to
        # these widths instead of wrapping them around a full orbit.
        mids={k:vec([v.mid() for v in block.entries()]) for k,block in values.items()}
        ds=max(v.rad() for k,block in values.items() if k<72 for v in block.entries())
        dl=max(v.rad() for v in values[72].entries())
        uncertainty=(green[0]*ds+green[1]*dl).upper()
        cap,witness=self.solve_values(s,mids)
        component=A(witness["signed_newton_step"])+A(0,uncertainty)
        witness.update(signed_newton_step=box(component),absolute_lower=box(component.abs_lower()))
        return (cap+uncertainty).upper(),witness
    def solve_values(self,s,values):
        basis,forcing,boundary=self.eliminate(s,values)
        rhs=M(cut(forcing[-1],rows,[0]).tolist()+values[72].tolist())
        x=boundary.solve(-rhs);assert all(v.is_finite() for v in x.entries())
        return signed_peak((d*x+g for d,g in zip(basis[:-1],forcing[:-1])),[x[25,0],x[27,0]])
    def closing_weights(self,s):
        basis,_,boundary=self.eliminate(s,{})
        ci=boundary.inv();assert all(v.is_finite() for v in ci.entries())
        close=A(0);level=A(0)
        for block in basis[:-1]+[cut(identity(28),[25,27],idx)]:
            for row in (block*ci).tolist():
                close=max(close,sum(v.abs_upper() for v in row[:26]).upper())
                level=max(level,sum(v.abs_upper() for v in row[26:]).upper())
        return close,level

def run(which,center,half,N,first,stop):
    ctx.prec=384;b,h=F(center),F(half);assert h>0 and abs(b)+h<=1 and 0<=first<stop<=N+1
    panels=list(range(72)) if which=="all" else list(map(int,which.split(",")))
    assert len(set(panels))==len(panels) and all(0<=k<72 for k in panels)
    terms,sources=load_forcing(panels,b,h,which=="all")
    degrees=[len(t.mid)-1 for t in terms.values()]
    ellipse=ROOT/"family-inverse-p36-ellipse-2_1.json";doc=read(ellipse)
    assert doc["certified"] and doc["ellipse_ratio"]=="2" and len(doc["samples"])==13
    green=ROOT/"family-green-104.json";real_bounds=None
    if which=="all":
        real=read(green);assert real["ellipse"]==sha(ellipse)
        real_bounds=(A(real["uniform_inverse"]),A(real["uniform_level_inverse"]))
    tag="-".join([which,str(b).replace("/","_"),str(h).replace("/","_"),str(N)])
    dest=ROOT/"family-forcing"/tag;dest.mkdir(parents=True,exist_ok=True)
    solver=ShootingSolve(doc["samples"])
    for i in range(first,stop):
        f=dest/f"{i:03}.json"
        if f.exists():
            rec=read(f);assert rec["sources"]==sources and rec["ellipse"]==sha(ellipse)
            if which=="all":assert rec["retained_degrees"]==degrees and rec["green"]==sha(green)
            continue
        s=a(b)+a(h)*(A.pi()*i/N).cos()
        cap,witness=solver.point(s,terms,real_bounds);assert cap.is_finite()
        point=dict(index=i,N=N,sources=sources,ellipse=sha(ellipse),value=box(cap),midpoint_witness=witness)
        if which=="all":point.update(retained_degrees=degrees,green=sha(green))
        tmp=f.with_suffix(".tmp");tmp.write_text(json.dumps(point));tmp.replace(f)
    if not all((dest/f"{i:03}.json").exists() for i in range(N+1)):return
    files=[dest/f"{i:03}.json" for i in range(N+1)];values=[];witnesses=[]
    for i,f in enumerate(files):
        rec=read(f);assert (rec["N"],rec["index"],rec["sources"],rec["ellipse"])==(N,i,sources,sha(ellipse))
        if which=="all":assert rec["retained_degrees"]==degrees and rec["green"]==sha(green)
        values.append(A(rec["value"]))
        if "midpoint_witness" in rec:witnesses.append(dict(index=i,**rec["midpoint_witness"]))
    # Each affine subellipse lies in the cell's own ratio-two ellipse by
    # convexity. The Green function is holomorphic on the global ellipse.
    B=A(doc["shooting_inverse_norm"]);Mfun=B*max(t.complex_cap for t in terms.values())
    tail=(2*Mfun/A(2)**N).upper()
    L=interpolation_norm(N);mid=(L*(max(values)+tail)+tail).upper()
    seam_errors=[terms[k].error for k in panels];ds=max(seam_errors);dl=terms[72].error
    out=dict(panels=panels,levels=True,normalized_interval=list(map(str,(b-h,b+h))),N=N,model_midpoint_action=box(mid),
             seam_remainder=box(ds),level_remainder=box(dl),max_at_nodes=box(max(values)),tail=box(tail),
             interpolation_norm=box(L),sources=sources,ellipse=sha(ellipse),node_pins=list(map(sha,files)))
    if which=="all":
        out.update(individual_seam_remainders=list(map(box,seam_errors)),retained_degrees=degrees,
                   discarded_real_midpoint_norms=[box(t.trimmed) for t in terms.values()])
    if witnesses:
        out["largest_sampled_midpoint_witness"]=max(witnesses,key=lambda w:A(w["absolute_lower"]).lower())
    if green.exists():
        g=read(green);assert g["ellipse"]==sha(ellipse)
        out.update(green=sha(green),physical_defect_action=box((mid+A(g["uniform_inverse"])*ds+A(g["uniform_level_inverse"])*dl).upper()))
    tmp=dest/f"result-{first}-{stop}.tmp";tmp.write_text(json.dumps(out,indent=2));tmp.replace(dest/"result.json")
    print("signed panels",len(panels),"and levels, mass cell",b,h,"inverse of midpoint forcing",float(mid),"tail",float(tail),flush=True)

def plan():
    ctx.prec=384
    panels=[k for k in range(72) if (ROOT/"signed-cover"/f"{k:02}.json").exists()]
    edges={F(-1),F(1)}
    for k in panels:
        for c in read(ROOT/"signed-cover"/f"{k:02}.json")["cells"]:
            b,h=F(c["center"]),F(c["halfwidth"]);edges.update((b-h,b+h))
    ellipse=ROOT/"family-inverse-p36-ellipse-2_1.json";real=ROOT/"family-green-104.json"
    doc=read(ellipse);green=read(real)
    assert doc["certified"] and doc["ellipse_ratio"]=="2" and green["ellipse"]==sha(ellipse)
    rows=[];edges=sorted(edges)
    for left,right in zip(edges,edges[1:]):
        b,h=(left+right)/2,(right-left)/2;terms,sources=load_forcing(panels,b,h,True)
        Mfun=A(doc["shooting_inverse_norm"])*max(t.complex_cap for t in terms.values())
        N=next(n for n in range(8,513,8) if 2*Mfun/A(2)**n<a("1e-20"))
        delta=(A(green["uniform_inverse"])*max(terms[k].error for k in panels)+A(green["uniform_level_inverse"])*terms[72].error).upper()
        rows.append(dict(center=str(b),halfwidth=str(h),N=N,tail=box((2*Mfun/A(2)**N).upper()),
                         physical_uncertainty=box(delta),sources=sources))
        print("covered panels",len(panels),"cell",left,right,"Lobatto degree",N,
              "uncertainty",float(delta),"retained degrees",sorted({len(t.mid)-1 for t in terms.values()}),flush=True)
    if len(panels)==72:
        path=ROOT/"family-forcing-plan.json";tmp=path.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(panels=panels,cells=rows,ellipse=sha(ellipse),green=sha(real)),indent=2));tmp.replace(path)

if __name__=="__main__":
    if sys.argv[1]=="plan":plan()
    else:run(*sys.argv[1:4],*map(int,sys.argv[4:7]))
