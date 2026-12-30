"""Refine the E36 level target numerically using its signed interval tapes.

The rigorous central-cell calculation works about the exact root. This file
provides a more accurate representative for off-center numerical shooting.
"""
from nominal_inverse import *
from zipfile import ZipFile

def controls():
    point=pinned(OLD/"inputs/signed35-recentered.json",score["Y_pin"])
    r0=[]
    with ZipFile(OLD/"inputs/point-tapes35.zip") as z:
        for k,h,h2 in point["tape_sha256"]:
            blob=z.read(f"{k:02}.json")
            assert len(r0)==k and hashlib.sha256(blob).hexdigest()==h==h2
            y=list(map(iv,json.loads(blob)["endpoint"]))
            r0.append([v-x for v,x in zip(y,X[(k+1)%72])])
    border=Border()
    def unborder(d):
        g=[M(28,1)]
        for k,r in enumerate(d):g.append(Astep[k]*g[-1]+vec([v.mid() for v in r]))
        p=-border.E*cut(g[-1],rows,[0])
        return [[v.mid() for v in (cut(border.D[k],range(28),range(26))*p+g[k]).entries()] for k in range(72)],p[25,0].mid()
    return r0,unborder

def first_center():
    defects,solve=controls()
    dx,dt=solve(defects)
    return [[(v+w).mid() for v,w in zip(x,d)] for x,d in zip(X,dx)],(T+dt).mid()

def run():
    r0,unborder=controls()
    zero=[A(0)]*28
    xx=X;period=T
    hist=[]
    for n in [8,12]:
        flow=Probe(n,"probe-quad",40)
        base=[flow(k,x,m,T,zero)[0] for k,x in enumerate(X)]
        for it in range(3):
            r=[]
            for k,x in enumerate(xx):
                y=flow(k,x,m,period,zero)[0]
                nxt=(k+1)%72
                r.append([a.mid()+b-c-(d-e) for a,b,c,d,e in zip(r0[k],y,base[k],xx[nxt],X[nxt])])
            dx,dt=unborder(r)
            mx=max(vmax(dx),abs(dt))
            hist.append(dict(steps=n,iteration=it,correction=number(mx)))
            print("nominal refinement",n,it,float(mx),flush=True)
            xx=[[(v+w).mid() for v,w in zip(x,d)] for x,d in zip(xx,dx)]
            period=(period+dt).mid()
            if mx<a("1e-22"):break
        flow.close()
    assert all(abs(x-y)<a(score["rho"]) for row,base in zip(xx,X) for x,y in zip(row,base))
    assert all(abs(xx[0][j]-X[0][j])<a("1e-250") for j in chart["anchors"])
    assert abs(period-T)<a(score["rho"])
    out=dict(knots=[[number(v) for v in row] for row in xx],period=number(period),angle="0",
             numerical_levels=[number(v) for v in invariants(xx[0],m)],iterations=hist,
             point_sha=score["Y_pin"],role="numerical representative inside the verified E36 box")
    (ROOT/"nominal-refined.json").write_text(json.dumps(out,indent=2))
if __name__=="__main__":run()
