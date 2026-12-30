"""Verify invertibility of a mass-dependent bordered shooting model on the whole range."""
from node_inverse import *
from mass_curve import product
from math import cos,pi

def cardinal(nodes):
    out=[]
    for z in nodes:
        pol=[F(1)];den=F(1)
        for v in nodes:
            if z!=v:pol=product(pol,v);den*=z-v
        out.append([a(c/den) for c in pol])
    return list(zip(*out))

class MatrixSeries:
    # The tail is a uniform induced infinity-norm bound for |s| <= 1.
    disk=A(1)
    def __init__(self,coef,tail=None):
        self.c=coef;self.tail=A(0) if tail is None else tail.upper()
        self.n=[(norm(t)*self.disk**i).upper() for i,t in enumerate(coef)];self.size=(sum(self.n)+self.tail).upper()

def fit(card,samples):
    return MatrixSeries([sum((v*b for v,b in zip(row,samples)),M(samples[0].nrows(),samples[0].ncols())) for row in card])

def multiply(x,y,degree):
    high=min(degree,len(x.c)+len(y.c)-2)
    out=[M(x.c[0].nrows(),y.c[0].ncols()) for _ in range(high+1)]
    tail=x.tail*y.size+y.tail*sum(x.n)
    for i,aa in enumerate(x.c):
        for j,bb in enumerate(y.c):
            if i+j>high:tail+=x.n[i]*y.n[j]
            else:out[i+j]+=aa*bb
    return MatrixSeries(out,tail)

def ellipse_bound(coefficients,tail,ellipse):
    # Convert the entire residual before taking absolute values. The original
    # truncation bound holds unchanged for every real -1 <= s <= 1.
    from spectral_seam import chebyshev
    cells=[M(coefficients[0].nrows(),coefficients[0].ncols()) for _ in coefficients]
    for i,mat in enumerate(coefficients):
        for j,z in enumerate(chebyshev([F(0)]*i+[F(1)])):
            if z:cells[j]+=a(z)*mat
    caps=[(norm(t)*(ellipse**j+ellipse**(-j))/2).upper() for j,t in enumerate(cells)]
    return (sum(caps)+tail).upper(),caps

def run(degree,ellipse_ratio="1"):
    assert degree>=12
    ctx.prec=384;ratio=F(ellipse_ratio);assert ratio>=1
    ellipse=a(ratio);MatrixSeries.disk=(ellipse+1/ellipse)/2
    paths=[ROOT/"node-models"/f"{i:02}.json" for i in range(13)]
    records=[read(p) for p in paths]
    nodes=[]
    for i,doc in enumerate(records):
        path=ROOT/"family-nodes"/f"{i:02}.json"
        assert doc["node_sha"]==sha(path) and doc["node"]==i
        nodes.append(F(read(path)["normalized_mass"]))
    assert min(nodes)==-1 and max(nodes)==1 and len(set(nodes))==13
    card=cardinal(nodes);lift=M(30,28)
    for j,i in enumerate(free):lift[i,j]=1
    lift[0,26]=1;lift[28,25]=1;lift[29,27]=1
    head=cut(lift,idx,idx)
    states=[lift for _ in nodes];tree=[]
    def boundary(d,g):
        return M(cut(cut(d,idx,idx)-head,rows,idx).tolist()+(g*head).tolist())
    for k in range(72):
        samples=[]
        for j,doc in enumerate(records):
            b=M(30,30)
            for i,row in enumerate(doc["matrix"][k]):
                for l,v in enumerate(row):b[i,l]=a(v)
                b[i,28]=a(doc["time"][k][i])
                if k==71:b[i,29]=a(doc["angle"][i])
            b[28,28]=b[29,29]=1
            states[j]=b*states[j];samples.append(b)
        matrix=fit(card,samples)
        tree.append((matrix,A(1),A(1),max(A(1),matrix.size)))
    gs=[M([list(map(a,row)) for row in doc["levels"]]) for doc in records]
    inverse_samples=[boundary(d,g).inv() for d,g in zip(states,gs)]
    assert all(v.is_finite() for z in inverse_samples for v in z.entries())
    cinv=fit(card,inverse_samples);gradient=fit(card,gs)
    while len(tree)>1:
        nxt=[]
        for i in range(0,len(tree)-1,2):
            left,u,v,p=tree[i];right,U,V,P=tree[i+1]
            block=multiply(right,left,degree)
            nxt.append((block,(right.size*u+U).upper(),max(v,(P*u+V).upper()),max(p,(P*left.size).upper())))
        if len(tree)%2:nxt.append(tree[-1])
        tree=nxt
        print("remaining time blocks",len(tree),flush=True)
    whole,forcing,maxforcing,maxprefix=tree[0]
    coef=[]
    for i,t in enumerate(whole.c):
        d=t*lift;u=cut(d,idx,idx)
        if i==0:u-=head
        g=gradient.c[i]*head if i<len(gradient.c) else M(2,28)
        coef.append(M(cut(u,rows,idx).tolist()+g.tolist()))
    boundary_model=MatrixSeries(coef,whole.tail)
    # Additional inverse samples are proposals from the polynomial boundary
    # matrix. Their accuracy is checked by multiplication against the full
    # enclosed boundary model, including its propagated truncation tail.
    grid=[F(round(cos(pi*j/degree)*(1<<32)),1<<32) for j in range(degree+1)]
    inverse_samples=[]
    for z in grid:
        c=boundary_model.c[-1]
        for block in reversed(boundary_model.c[:-1]):c=c*a(z)+block
        inv=M([[v.mid() for v in row] for row in c.tolist()]).inv()
        assert all(v.is_finite() for v in inv.entries())
        inverse_samples.append(inv)
    cinv=fit(cardinal(grid),inverse_samples)
    prod=multiply(cinv,boundary_model,degree)
    ec=prod.c[:];ec[0]=ec[0]-identity(28)
    power=MatrixSeries(ec,prod.tail);eb,cb=ellipse_bound(ec,prod.tail,ellipse);q=min(power.size,eb)
    info=dict(nodes=list(map(str,nodes)),samples=[sha(p) for p in paths],degree=degree,
              normalized_mass_interval=["-1","1"],target_mass_interval=["0.000013063","0.000013083"],
              reduced_inverse_defect=box(q),power_defect=box(power.size),tail=box(prod.tail),ellipse_ratio=str(ratio),chebyshev_bounds=list(map(box,cb)),
              full_product=box(whole.size),whole_tail=box(whole.tail),inverse_proposal_norm=box(cinv.size),
              forcing=box(forcing),max_forcing=box(maxforcing),max_prefix=box(maxprefix),
              certified=bool(q<1),scope="Exact polynomial surrogate Jacobian, independent of flow approximation error.")
    if q<1:
        B=(cinv.size/(1-q)).upper()
        info.update(reduced_inverse_norm=box(B),shooting_inverse_norm=box((maxprefix*B*max(1,forcing)+maxforcing).upper()))
    suffix="" if ratio==1 else f"-ellipse-{ratio.numerator}_{ratio.denominator}"
    out=ROOT/f"family-inverse-p{degree}{suffix}.json";tmp=out.with_suffix(".tmp")
    tmp.write_text(json.dumps(info,indent=2));tmp.replace(out)
    print("uniform surrogate inverse",bool(q<1),"defect",float(q),"truncation",float(prod.tail),flush=True)
if __name__=="__main__":run(int(sys.argv[1]),*sys.argv[2:3])
