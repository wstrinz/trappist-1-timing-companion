"""Bound shifted full-return inverses for the polynomial family of panel matrices."""
from family_inverse import *

def run(mode,degree):
    assert mode in ("planar","normal");ctx.prec=320;MatrixSeries.disk=A(1)
    dim=28 if mode=="planar" else 14
    folder=ROOT/("node-models" if mode=="planar" else "normal-models")
    paths=[folder/f"{i:02}.json" for i in range(13)];docs=[read(path) for path in paths];nodes=[]
    for i,doc in enumerate(docs):
        ref=ROOT/"family-nodes"/f"{i:02}.json";assert doc["node_sha"]==sha(ref)
        nodes.append(F(read(ref)["normalized_mass"]))
    card=cardinal(nodes);tree=[];sizes=[]
    for k in range(72):
        tree.append(fit(card,[M([list(map(a,row)) for row in doc["matrix"][k]]) for doc in docs]))
    while len(tree)>1:
        sizes.append([t.size for t in tree])
        nxt=[multiply(tree[i+1],tree[i],degree) for i in range(0,len(tree)-1,2)]
        if len(tree)%2:nxt.append(tree[-1])
        tree=nxt
    P=tree[0];out=[]
    grid=[F(round(cos(pi*j/degree)*(1<<32)),1<<32) for j in range(degree+1)]
    grid_card=cardinal(grid)
    for shift in ([1] if mode=="planar" else [-1,1]):
        c=P.c[:];c[0]=c[0]+shift*identity(dim);Q=MatrixSeries(c,P.tail)
        samples=[]
        for z in grid:
            v=c[-1]
            for b in reversed(c[:-1]):v=a(z)*v+b
            v=M([[t.mid() for t in row] for row in v.tolist()]).inv()
            assert all(t.is_finite() for t in v.entries())
            samples.append(v)
        V=fit(grid_card,samples);test=multiply(V,Q,degree)
        err=test.c[:];err[0]=err[0]-identity(dim)
        q=ellipse_bound(err,test.tail,A(1))[0]
        result=dict(shift=shift,defect=box(q),certified=bool(q<1))
        if q<1:
            B=(V.size/(1-q)).upper();result["inverse_cap"]=box(B)
            # An independent matrix perturbation at each leaf is propagated
            # with the actual signed norms of the balanced partial products.
            for p in range(6,61):
                delta=F(1,10**p);e=[a(delta)]*72
                for sz in sizes:
                    ne=[(sz[i+1]*e[i]+sz[i]*e[i+1]+e[i]*e[i+1]).upper() for i in range(0,len(e)-1,2)]
                    if len(e)%2:ne.append(e[-1])
                    e=ne
                if B*e[0]<1:
                    result.update(admissible_panel_norm_error=str(delta),perturbed_resolvent_test=box((B*e[0]).upper()))
                    break
        out.append(result)
        print(mode,"shift",shift,"q",float(q),"panel tolerance",result.get("admissible_panel_norm_error"),flush=True)
    dest=ROOT/f"family-{mode}-resolvents.json"
    dest.write_text(json.dumps(dict(normalized_interval=["-1","1"],degree=degree,models=list(map(sha,paths)),
        shifts=out,scope="Polynomial model and sufficient physical per-panel derivative error thresholds"),indent=2))
    if all(v["certified"] for v in out) and (ROOT/f"family-{mode}-segments.json").exists():
        from cyclic_green import combine
        combine(mode)
if __name__=="__main__":run(sys.argv[1],int(sys.argv[2]))
