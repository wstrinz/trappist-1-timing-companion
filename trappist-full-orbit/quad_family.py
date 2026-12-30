"""Numerical high-precision interpolation nodes tied to one E36 level target."""
from recenter import *
from math import cos,pi

def prepare():
    root_file=ROOT/"tight-nominal-root.json";point=read(root_file)
    p=ROOT/"family-target.json"
    if p.exists():return
    x=list(map(a,point["state"][0]))
    for j in chart["anchors"]:x[j]=X[0][j]
    level=[number(z) for z in invariants(x,m)]
    out=dict(reference=sha(root_file),level=level,exact_target_intervals=point["level_intervals"],
             definition="fixed numerical levels inside the enclosure of the nominal exact-orbit levels")
    with p.open("x") as f:json.dump(out,f,indent=2)

def solve(first,stop,n):
    target=read(ROOT/"family-target.json");target_values=list(map(a,target["level"]))
    original=read(ROOT/"mass-polynomial.json")
    coef=[list(map(a,row)) for row in original["coefficients"]]
    for j in phase:coef[0][j]=X[0][j]
    high=Probe(n,"probe-quad",40);sh=Shooting(X)
    sh.target=target_values
    dest=ROOT/"family-nodes";dest.mkdir(exist_ok=True)
    for j in range(first,stop):
        node=F(round(cos(pi*j/12)*(1<<24)),1<<24)
        mu=node*F("1e-8");mm=m[:];mm[3]+=a(mu)
        z=coef[-1]
        for row in reversed(coef[:-1]):z=[v+a(node)*w for v,w in zip(row,z)]
        state=([z[k*28:(k+1)*28] for k in range(72)],z[-2],z[-1])
        path=dest/f"{j:02}.json"
        if path.exists():
            data=read(path);assert data["target_sha"]==sha(ROOT/"family-target.json")
            if data["steps"]>=n and A(data["history"][-1]["correction"])<a("1e-20"):continue
            state=([[a(v) for v in row] for row in data["knots"]],a(data["period"]),a(data["angle"]))
        hist=[]
        for it in range(7):
            if it in (0,3):sh.correction(state,mm)
            x,t,angle=state;rr=[]
            for k,row in enumerate(x):
                y,_=high(k,row,mm,t,sh.zero)
                if k==71:y=rot(y,angle.cos(),angle.sin())
                rr.append([v-w for v,w in zip(y,x[(k+1)%72])])
            lev=[v-w for v,w in zip(invariants(x[0],mm),target_values)]
            g=[M(28,1)]
            for k,r in enumerate(rr):
                v=sh.last_blocks[k]*g[-1]+vec([u.mid() for u in r])
                g.append(vec([u.mid() for u in v.entries()]))
            p=sh.last_reduced.solve(vec([-g[-1][i,0] for i in rows]+[-v.mid() for v in lev]))
            dx=[[u.mid() for u in (d*p+v).entries()] for d,v in zip(sh.last_basis[:-1],g[:-1])]
            size=max(vmax(dx),p[25,0].abs_upper(),p[27,0].abs_upper())
            hist.append(dict(correction=number(size),all_seams=number(vmax(rr)),levels=list(map(number,lev))))
            print("node",j,it,"seams",float(vmax(rr)),"correction",float(size),flush=True)
            out=dict(normalized_mass=str(node),mass_offset=str(mu),steps=n,target_sha=sha(ROOT/"family-target.json"),
                     knots=[[number(v) for v in row] for row in x],period=number(t),angle=number(angle),
                     history=hist,numerical_only=True)
            tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(out));tmp.replace(path)
            if size<a("1e-20"):break
            state=advance(state,(dx,p[25,0].mid(),p[27,0].mid()),A(1))
    high.close();sh.flow.close()
if __name__=="__main__":
    if sys.argv[1]=="prepare":prepare()
    else:solve(*map(int,sys.argv[1:4]))
