"""Bound geometry over whole real panels of the exact nominal E36 orbit."""
from endpoint import *

def mass_rhs(base,tangent):
    ctx.cap=2
    z=[S([p,q]) for p,q in zip(base,tangent)]
    mass=[S([p,int(j==3)]) for j,p in enumerate(m)]
    return [v[1] for v in f(z,mass,lam)]

def mass_step(base,tangent,h,depth=0):
    # Nonautonomous linear equation on the already admitted base-state tube.
    tau=A(0).union(h.upper())
    slope=mass_rhs(base,tangent)
    pad=[(a(".00001")+(t.rad()+abs(h*s))/16).upper() for t,s in zip(tangent,slope)]
    tube=[t.union(t+tau*s)+A(0,p) for t,s,p in zip(tangent,slope,pad)]
    for _ in range(30):
        rhs=mass_rhs(base,tube)
        image=[t+tau*s for t,s in zip(tangent,rhs)]
        if all(b.contains_interior(v) for b,v in zip(tube,image)):
            return [t+h*s for t,s in zip(tangent,rhs)]
        tube=[b if b.contains_interior(v) else b.union(v)+A(0,p) for b,v,p in zip(tube,image,pad)]
    if depth==3:raise ArithmeticError("mass tangent Picard tube")
    mid=mass_step(base,tangent,h/2,depth+1)
    return mass_step(base,mid,h/2,depth+1)

def integrate_domain(k,order=7,steps=64):
    ctx.prec=160
    eps=A(0,a(score["rho"]).upper())
    xx=[x if k==0 and i in chart["anchors"] else x+eps for i,x in enumerate(X[k])]
    drift=[sum(m[i+1]*xx[14+2*i+j] for i in range(7))/sum(m) for j in (0,1)]
    y=xx[:14]+[v-drift[i%2] for i,v in enumerate(xx[14:])]
    incoming=[-(xx[14+2*2+j]-drift[j])/sum(m) for j in (0,1)]
    tangent=[A(0)]*14+incoming*7
    least_star=A(100);least_pair=A(100);maxw=A(0);maxq=A(0)
    for _ in range(steps):
        h=(T+eps)/(72*steps)
        y,b=step(y,h,m,lam,order)
        tangent=mass_step(b,tangent,h)
        pos=[b[i:i+2] for i in range(0,14,2)]
        speed=[(b[i]**2+b[i+1]**2).sqrt() for i in range(14,28,2)]
        dist=[(x**2+y**2).sqrt() for x,y in pos]
        least_star=min(least_star,min(z.lower() for z in dist))
        maxw=max(maxw,max(z.upper() for z in speed));maxq=max(maxq,max(z.upper() for z in dist))
        for i in range(7):
            for j in range(i):
                r=sum((v-w)**2 for v,w in zip(pos[i],pos[j])).sqrt()
                least_pair=min(least_pair,r.lower())
    assert least_star>a("0.8") and least_pair>a("0.18") and maxw<2 and maxq<10
    folder=ROOT/"nominal-domains";folder.mkdir(exist_ok=True)
    recoil=[(y[14+2*2+j]+sum(m[i+1]*tangent[14+2*i+j] for i in range(7)))/m[0] for j in (0,1)]
    mass_column=tangent[:14]+[v+recoil[i%2] for i,v in enumerate(tangent[14:])]
    if k==71:mass_column=nominal_rot(mass_column)
    assert all(v.is_finite() for v in mass_column)
    out=dict(panel=k,order=order,steps=steps,center=score["center"],radius=score["rho"],
             mass_column=list(map(box,mass_column)),
             min_star=box(least_star),min_planet_pair=box(least_pair),max_w=box(maxw),max_q=box(maxq))
    (folder/f"{k:02}.json").write_text(json.dumps(out,indent=2))
    print("domain",k,float(least_star),float(least_pair),float(maxw),flush=True)

if __name__=="__main__":
    for k in range(int(sys.argv[1]),int(sys.argv[2])):integrate_domain(k)
