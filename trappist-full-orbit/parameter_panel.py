"""Validated mass Taylor coefficients and a remainder for one polynomial shooting seam."""
from native_flow import *
from math import comb

def translate(coef,base,h,p):
    # Coefficients in u of g(base+h*u). A ball-valued base gives simultaneous
    # enclosures of h^j g^(j)/j! at every mass in that ball.
    out=[]
    for j in range(p+1):
        z=A(0)
        for n in reversed(range(j,len(coef))):z=z*base+comb(n,j)*coef[n]
        out.append(z*h**j)
    return out

def run(k,base,halfwidth,p,filename="mass-polynomial.json"):
    ctx.prec=224
    ctrl=read(ROOT/"native-controls.json")
    assert sha(ROOT/"interval_flow.cpp")==ctrl["source"] and sha(ROOT/"adm-2.graph")==ctrl["graph"]
    path=ROOT/filename;raw=read(path)
    coef=[list(map(a,row)) for row in raw["coefficients"]]
    for i in phase:coef[0][i]=X[0][i]
    by_component=list(zip(*coef));b=a(base);h=a(halfwidth)
    assert abs(F(base))+F(halfwidth)<=1 and 0<F(halfwidth)<=1 and 1<=p<=12
    def jet(c,j):return translate(by_component[j],c,h,p)
    flow=NativeFlow(ROOT/"adm-2.graph",224,18,64,p)
    source=ROOT/"tight-nominal-root.json"
    level_record=read(source) if source.exists() else None
    def residual(c):
        ctx.cap=p+1
        mjet=translate([m[3],delta],c,h,p)
        injet=[jet(c,28*k+j) for j in range(28)]
        y=[S(z) for z in flow.jet(injet+[mjet,jet(c,-2)])]
        if k==71:
            angle=S(jet(c,-1));y=rot(nominal_rot(y),angle.cos(),angle.sin())
        dest=(k+1)%72
        rr=[v-S(jet(c,28*dest+j)) for j,v in enumerate(y)]
        if k==71:
            xx=[S(jet(c,j)) for j in range(28)]
            masses=[S([v]) for v in m];masses[3]=S(mjet)
            levels=invariants(xx,masses)
            radius=a(score["rho"])
            root=[v if j in chart["anchors"] else v+A(0,radius.upper()) for j,v in enumerate(X[0])]
            targets=list(map(A,level_record["level_intervals"])) if level_record else invariants(root,m)
            rr.extend(v-w for v,w in zip(levels,targets))
        return [[v[j] for j in range(p+1)] for v in rr]
    center=residual(b);all_at=residual(b+A(0,h.upper()));flow.close()
    rows=[];u=A(0,1)
    for cc,whole in zip(center,all_at):
        assert cc[-1].overlaps(whole[-1])
        v=whole[-1]
        for z in reversed(cc[:-1]):v=z+u*v
        rows.append(dict(coefficients=[z.str(60,more=True) for z in cc[:-1]],
                        remainder_coefficient=whole[-1].str(60,more=True),signed=v.str(60,more=True)))
    folder=ROOT/"parameter-tapes"
    if filename!="mass-polynomial.json":folder=folder/sha(path)
    folder.mkdir(exist_ok=True,parents=True)
    ident=f"{k:02}-{F(base).numerator}_{F(base).denominator}-{F(halfwidth).numerator}_{F(halfwidth).denominator}-p{p}"
    out=dict(panel=k,normalized_center=str(base),normalized_halfwidth=str(halfwidth),degree=p,rows=rows,
             polynomial_sha=sha(path),native_controls=sha(ROOT/"native-controls.json"),physical_halfwidth=number(delta*h),
             nominal_level_tape=level_record["tape_sha"] if level_record and k==71 else None)
    (folder/f"{ident}.json").write_text(json.dumps(out,indent=1))
    print(ident,"max covered seam",max(float(A(z["signed"]).abs_upper()) for z in rows[:28]),
          "point seam",max(float(abs(z[0]).upper()) for z in center[:28]),flush=True)
if __name__=="__main__":run(int(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]),*sys.argv[5:])
