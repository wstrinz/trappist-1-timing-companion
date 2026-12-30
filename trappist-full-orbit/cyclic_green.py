"""Certify a uniform inverse bound for the shifted, 72-seam cyclic systems."""
from family_inverse import *

def segments(seq,degree):
    # Prefixes and suffixes include the whole segment and exclude the empty
    # product. The interior bound also includes the empty product.
    if len(seq)==1:
        return seq,seq,max(A(1),seq[0].size)
    split=len(seq)//2
    lp,ls,le=segments(seq[:split],degree)
    rp,rs,re=segments(seq[split:],degree)
    bound=max(le,re,(max(t.size for t in rp)*max(t.size for t in ls)).upper())
    whole=multiply(rp[-1],lp[-1],degree)
    pref=lp+[multiply(t,lp[-1],degree) for t in rp[:-1]]+[whole]
    suff=[whole]+[multiply(rs[0],t,degree) for t in ls[1:]]+rs
    return pref,suff,bound

def build(mode,degree,per_panel=False):
    ctx.prec=224;MatrixSeries.disk=A(1);assert mode in ("planar","normal")
    folder="node-models" if mode=="planar" else "normal-models"
    paths=[ROOT/folder/f"{i:02}.json" for i in range(13)];docs=[read(p) for p in paths]
    nodes=[]
    for i,doc in enumerate(docs):
        f=ROOT/"family-nodes"/f"{i:02}.json";assert sha(f)==doc["node_sha"]
        nodes.append(F(read(f)["normalized_mass"]))
    card=cardinal(nodes)
    panels=[fit(card,[M([list(map(a,row)) for row in doc["matrix"][k]]) for doc in docs]) for k in range(72)]
    prefix,suffix,inside=segments(panels,degree)
    pref=max([A(1)]+[p.size for p in prefix[:-1]])
    forcing=(1+sum(s.size for s in suffix[1:])).upper()
    p=ROOT/f"family-{mode}-segments.json"
    if per_panel:
        original=read(p)
        assert original["models"]==list(map(sha,paths)) and original["degree"]==degree
        # A defect at seam k propagates through panels k+1,...,71 to the
        # terminal equation. The last seam has the empty product.
        gains=[s.size for s in suffix[1:]]+[A(1)]
        assert len(gains)==72
        out=dict(models=original["models"],segments=sha(p),normalized_interval=["-1","1"],
                 terminal_gains=list(map(box,gains)),degree=degree)
        dest=ROOT/f"family-{mode}-terminal-gains.json"
        tmp=dest.with_suffix(".tmp");tmp.write_text(json.dumps(out,indent=2));tmp.replace(dest)
        print(mode,"verified individual terminal gains",float(max(gains)),flush=True)
        return
    p.write_text(json.dumps(dict(models=list(map(sha,paths)),degree=degree,prefix=box(pref),
                 terminal_forcing=box(forcing),largest_segment=box(inside)),indent=1))
    print(mode,"prefix",float(pref),"suffix sum",float(forcing),"largest segment",float(inside),flush=True)

def combine(mode):
    ctx.prec=256;sf=ROOT/f"family-{mode}-segments.json";rf=ROOT/f"family-{mode}-resolvents.json"
    partial=read(sf);shifted=read(rf);assert shifted["models"]==partial["models"]
    out=[]
    for s in shifted["shifts"]:
        assert s["certified"] and A(s["defect"])<1
        # For seam forcing f_j, forward substitution gives a particular
        # solution bounded by 72*largest_segment and terminal forcing bounded
        # by the suffix sum. The endpoint solve is (P +/- I)x0 = rhs.
        cap=(72*A(partial["largest_segment"])+A(partial["prefix"])*A(s["inverse_cap"])*A(partial["terminal_forcing"])).upper()
        tol=(1/cap).lower()
        out.append(dict(shift=s["shift"],inverse_norm=box(cap),strict_error_threshold=box(tol)))
        print(mode,s["shift"],"allowable uniform panel error <",float(tol),flush=True)
    (ROOT/f"family-{mode}-cyclic-green.json").write_text(json.dumps(dict(segments=sha(sf),resolvents=sha(rf),shifts=out),indent=2))

if __name__=="__main__":
    if sys.argv[1]=="join":combine(sys.argv[2])
    elif sys.argv[1]=="gains":build(sys.argv[2],int(sys.argv[3]),True)
    else:
        build(sys.argv[1],int(sys.argv[2]))
        if (ROOT/f"family-{sys.argv[1]}-resolvents.json").exists():combine(sys.argv[1])
