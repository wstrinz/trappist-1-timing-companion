"""Certify the full bordered contraction on a corrected-node box."""
from node_inverse import *
from local_certificate import exact_lower

def load_panel(node,mode,k,order,steps,source):
    path=ROOT/"node-tapes"/f"{node:02}"/f"{mode}-{order}-{steps}"/f"{k:02}.json"
    p=read(path)
    assert (p["node_sha"],p["panel"],p["mode"],p["state_halfwidth"],p["mass_halfwidth"])==(
        source,k,mode,"1e-15","1e-19")
    assert (p["order"],p["steps"],p["controls"])==(order,steps,sha(ROOT/"column-controls.json"))
    return p,sha(path)

def score_node(node,order,steps):
    assert node in (0,12)
    inv=NodeInverse(node);state,mm,path=node_state(node);source=sha(path)
    xx,t,angle=state;rho=a("1e-15");hmax=a("1e-19");noise=A(0,rho.upper())
    mx=mm[:];mx[3]+=A(0,hmax.upper())
    entrance=[v if i in phase else v+noise for i,v in enumerate(xx[0])]
    physical=[i for i in idx if i not in phase];grad=gradients(entrance,mx)
    dl=cut(grad,range(2),physical)-cut(inv.G,range(2),physical)
    levmap=-cut(inv.ci,idx,[26,27]);levw=[b*levmap for b in inv.b[:-1]]+[cut(levmap,[25,27],range(2))]
    true_levels=list(map(A,read(ROOT/"tight-nominal-root.json")["level_intervals"]))
    levdef=vec([v-u for v,u in zip(invariants(xx[0],mm),true_levels)])
    shape=[28]*72+[2];n=sum(shape);normrows=[A(0)]*n
    ys=[w*levdef for w in levw];ms=[w*cut(grad,range(2),[28]) for w in levw]
    times=[M(s,1) for s in shape];pins=[]
    ctx.prec=224
    for k in range(72):
        pp,pin=load_panel(node,"planar",k,order,steps,source)
        assert pp["indices"]==list(range(30))
        mat=M([list(map(A,c)) for c in pp["columns"]]).transpose()
        keep=physical if k==0 else list(idx)
        E=cut(mat,idx,keep)-cut(inv.A[k],idx,keep);dt=cut(mat,idx,[29])-inv.time[k]
        mass=cut(mat,idx,[28])
        c0=ROOT/"corrected-tapes"/f"{node:02}"/f"{k:02}.json";z=read(c0)
        assert z["node_sha"]==source and z["panel"]==k and z["native"]==sha(ROOT/"native-controls.json")
        r=vec(list(map(A,z["residual"])));pins.append([pin,sha(c0)])
        if k==71:
            y=list(map(A,pp["state"]));angleerr=vec(clockwise(y))-inv.angle
            minor=cut(gradients([v.union(w) for v,w in zip(y,entrance)],mx),range(2),omit).det()
            assert not minor.contains(0)
        offset=0
        for j,w in enumerate(inv.weights(k)):
            loc=w*E
            if k==0:loc+=levw[j]*dl
            sums=[sum(v.abs_upper() for v in row) for row in loc.tolist()]
            if k==71:sums=[v+d.abs_upper() for v,d in zip(sums,(w*angleerr).entries())]
            for i,v in enumerate(sums):normrows[offset+i]+=v
            times[j]+=w*dt;ys[j]+=w*r;ms[j]+=w*mass;offset+=shape[j]
    q=max((v+w.abs_upper()).upper() for v,w in zip(normrows,[u for b in times for u in b.entries()]))
    Y=max(z.abs_upper() for b in ys for z in b.entries());D=max(z.abs_upper() for b in ms for z in b.entries())
    out=dict(node=node,node_sha=source,model=sha(inv.path),q=box(q),point_defect=box(Y),mass_action=box(D),
             omitted_minor=box(minor),tapes=pins,level_enclosure=[box(z) for z in true_levels],scope="existence")
    if q<1 and Y<(1-q)*rho:
        h=exact_lower(min(hmax,a(".99")*((1-q)*rho-Y)/(D+1)).lower())
        assert h>0 and Y+a(h)*D+q*rho<rho
        center=F(read(path)["mass_offset"])+F("0.000013073")
        out.update(mass_halfwidth=str(h),mass_interval=[str(max(F(".000013063"),center-h)),str(min(F(".000013083"),center+h))])
    (ROOT/f"node-existence-{node:02}.json").write_text(json.dumps(out,indent=2))
    print("node",node,"q",float(q),"Y",float(Y),"D",float(D),"halfwidth",out.get("mass_halfwidth"),flush=True)
if __name__=="__main__":score_node(*map(int,sys.argv[1:4]))
