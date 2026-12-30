"""Prove holomorphic panel bounds on a shared complex mass disk around a real center."""
from parameter_panel import translate
from native_flow import *
from flint import acb as C
from tempfile import TemporaryDirectory

def solve_jet(graph,inputs,order,steps):
    length=len(inputs[0]);assert all(len(row)==length for row in inputs)
    words=[]
    for z in (v for row in inputs for v in row):
        for axis in (z.real,z.imag):
            for end in (axis.lower(),axis.upper()):words.extend(map(str,end.man_exp()))
    child=subprocess.run([str(ROOT/"complex-flow"),str(graph),"160",str(order),str(steps),str(length-1)],
                         input=" ".join(words)+"\n",capture_output=True,text=True)
    if child.returncode:raise ArithmeticError(child.stderr.strip())
    val=list(map(int,child.stdout.split()));assert len(val)==6*length*(len(inputs)-2)
    axes=[A((l,e)).union(A((r,e))) for l,r,e in zip(val[::3],val[1::3],val[2::3])]
    vals=[C(x,y) for x,y in zip(axes[::2],axes[1::2])]
    return [vals[i:i+length] for i in range(0,len(vals),length)]

def solve(graph,inputs,order,steps):
    return [row[0] for row in solve_jet(graph,[[v] for v in inputs],order,steps)]

def rectangle(radius):
    ball=A(0,radius.upper());return C(ball,ball)

def fixture():
    with TemporaryDirectory() as folder:
        graph=Path(folder)/"fixture.graph";graph.write_text("1 6\nx 0\nx 1\nx 2\ns 0\ni 3\n* 1 4\n5\n")
        eps=a(".002");x=C(1)+rectangle(eps);q=C(a(".25"),a(".012"))+rectangle(eps)
        y=solve(graph,[x,q,C(1)],8,48)[0]
        for z in (C(1),C(1+eps,eps),C(1-eps,-eps)):
            for mass in (C(a(".25"),a(".012")),C(a(".25")+eps,a(".012")-eps)):
                answer=((z*z.sqrt()+a("1.5")*mass).log()*a("2/3")).exp()
                assert y.contains(answer)
        from flint import acb_series
        ctx.cap=4
        z=C(1,a(".001"));mass=C(a(".25"),a(".012"))
        blocks=[[z,C(1),C(0),C(0)],[mass,C(a(".3")),C(0),C(0)],[C(1),C(0),C(0),C(0)]]
        ref=((acb_series(blocks[0]).sqrt()**3+a("1.5")*acb_series(blocks[1])).log()*a("2/3")).exp()
        jet=solve_jet(graph,blocks,12,48)[0]
        assert all(v.contains(ref[i]) for i,v in enumerate(jet))
        try:solve(graph,[C(-1),q,C(1)],8,32)
        except ArithmeticError:pass
        else:raise AssertionError("complex square-root branch cut admitted")
    meta=dict(engine=sha(ROOT/"complex-flow"),builder=sha(ROOT/"build_complex.py"),
              real_source=sha(ROOT/"interval_flow.cpp"),fixture_source=sha(ROOT/"complex_domain.py"))
    (ROOT/"complex-controls.json").write_text(json.dumps(meta,indent=2))
    print("complex analytic fixture and branch-cut rejection passed",flush=True)

def panel(k,b,outer,epsilon,order=8,steps=64):
    ctx.prec=224;b=F(b);outer=F(outer);epsilon=F(epsilon)
    assert -1<=b<=1 and outer>0 and epsilon>=0
    ctrl=read(ROOT/"complex-controls.json")
    assert ctrl["engine"]==sha(ROOT/"complex-flow") and ctrl["builder"]==sha(ROOT/"build_complex.py")
    assert ctrl["real_source"]==read(ROOT/"native-controls.json")["source"]
    extent=a(outer);err=rectangle(a(epsilon));path=ROOT/"family-polynomial.json"
    poly=[list(map(a,row)) for row in read(path)["coefficients"]]
    for j in phase:
        poly[0][j]=X[0][j];assert all(row[j].is_zero() for row in poly[1:])
    def range_at(j):
        terms=translate([row[j] for row in poly],a(b),extent,len(poly)-1)
        return C(terms[0])+rectangle(sum(v.abs_upper() for v in terms[1:]))
    mm=[C(v) for v in m];mm[3]+=delta*(C(a(b))+rectangle(extent))
    entrance=[range_at(k*28+j) for j in range(28)]
    dim=3 if epsilon else 2
    values=[w+err for i in range(0,28,2) for w in (entrance[i:i+2]+([C(0)] if dim==3 else []))]
    t=range_at(-2)+err;theta=range_at(-1)+err
    dest=[range_at(28*((k+1)%72)+j) for j in range(28)]
    graph=ROOT/f"adm-{dim}.graph"
    result=solve(graph,values+[mm[3],t],order,steps)
    if k==71:
        c,s=theta.cos(),theta.sin()
        for i in range(0,len(result),dim):result[i:i+2]=rot(nominal_rot(result[i:i+2]),c,s)
    dest=[v for j in range(0,28,2) for v in (dest[j:j+2]+([C(0)] if dim==3 else []))]
    upper=[abs(x-y).upper() for x,y in zip(result,dest)]
    if k==0:
        x=[z+err for z in entrance];positions=[[C(0),C(0)]]+[x[i:i+2] for i in range(0,14,2)]
        for i,p in enumerate(positions):
            for q in positions[:i]:
                rr=sum((v-w)**2 for v,w in zip(p,q))
                assert rr.real>0 or not rr.imag.contains(0)
        target=read(ROOT/"tight-nominal-root.json")
        upper.extend(abs(v-A(w)).upper() for v,w in zip(invariants(x,mm),target["level_intervals"]))
    bound=max(upper);assert bound.is_finite()
    out=dict(panel=k,center=str(b),outer=str(outer),unknown_perturbation=str(epsilon),spatial_dimension=dim,
             order=order,steps=steps,polynomial=sha(path),controls=sha(ROOT/"complex-controls.json"),
             graph=sha(graph),residual_bound=box(bound),row_bounds=list(map(box,upper)))
    if epsilon:out["jacobian_bound"]=box((bound/a(epsilon)).upper())
    folder=ROOT/"complex-domains";folder.mkdir(exist_ok=True)
    tag="-".join(str(s).replace("/","_") for s in (k,b,outer,epsilon,order,steps))
    (folder/f"{tag}.json").write_text(json.dumps(out,indent=1))
    print("analytic disk",k,b,outer,"residual cap",float(bound),flush=True)
if __name__=="__main__":
    if sys.argv[1]=="fixture":fixture()
    else:panel(int(sys.argv[1]),*sys.argv[2:5],*map(int,sys.argv[5:7]))
