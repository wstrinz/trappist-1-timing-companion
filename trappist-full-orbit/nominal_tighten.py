"""Tighten the nominal root and its two exact level enclosures using E36's q."""
from native_flow import *
from refine_nominal import first_center
from nominal_inverse import norm,identity

def run(order,steps,iterations):
    control=read(ROOT/"native-controls.json")
    assert control["source"]==sha(ROOT/"interval_flow.cpp") and control["graph"]==sha(ROOT/"adm-2.graph")
    ctx.prec=896
    graph=ROOT/"adm-2.graph";flow=NativeFlow(graph,224,order,steps,0)
    xx,period=first_center();border=Border();D=[cut(b,range(28),range(26)) for b in border.D]
    prefix=[identity(28)]
    for z in Astep:prefix.append(z*prefix[-1])
    pi=[p.inv() for p in prefix]
    # Each tape is an independent interval. Sum uncertainty only after
    # combining the signed shooting and propagation paths for that block.
    Gbounds=[]
    for k in range(72):
        W=-border.E*cut(prefix[72]*pi[k+1],rows,range(28))
        bound=norm(W)
        for j in range(72):
            B=D[j]*W
            if j>k:B+=prefix[j]*pi[k+1]
            bound=max(bound,norm(B))
        Gbounds.append(bound)
    e,ex=score["preconditioned_error_upper_for_selected_blocks"]["dyadic"];q=A((e,ex))
    assert 0<q<1
    tape_dir=ROOT/"tight-nominal";tape_dir.mkdir(exist_ok=True)
    history=[]
    for iteration in range(iterations):
        # Round proposals to exact rationals before evaluating or serializing.
        xx=[[a(number(v)) if k or i not in chart["anchors"] else X[k][i]
             for i,v in enumerate(row)] for k,row in enumerate(xx)]
        period=a(number(period))
        assert max(vmax([[v-u for v,u in zip(r,s)] for r,s in zip(xx,X)]),abs(period-T))<a(score["rho"])
        terms=[];g=[M(28,1)];uncertainty=A(0)
        for k,x in enumerate(xx):
            y=flow(x+[m[3],period])
            if k==71:y=nominal_rot(y)
            r=[v-w for v,w in zip(y,xx[(k+1)%72])]
            if k==71:
                for j in omit:r[j]=A(0)
            terms.append([v.str(65,more=True) for v in r])
            g.append(Astep[k]*g[-1]+vec([v.mid() for v in r]))
            uncertainty+=Gbounds[k]*max(v.rad().upper() for v in r)
        p=-border.E*cut(g[-1],rows,[0])
        dx=[(d*p+v).entries() for d,v in zip(D[:-1],g[:-1])]
        Y=max(abs(p[25,0]),vmax(dx))+uncertainty
        radius=(Y/(1-q)).upper()
        path=tape_dir/f"{order}-{steps}-{iteration}.json"
        path.write_text(json.dumps(dict(order=order,steps=steps,predictor=[[number(v) for v in row] for row in xx],
                  exact_entrance_anchors={str(i):seed["knots"][0][i] for i in chart["anchors"]},
                  period=number(period),signed=terms,uncertainty=box(uncertainty),distance=box(radius))))
        history.append(dict(tape=path.name,sha=sha(path),distance=box(radius)))
        print("nominal enclosure",iteration,float(radius),float(uncertainty),flush=True)
        bestfile=ROOT/"tight-nominal-root.json"
        if not bestfile.exists() or radius<A(read(bestfile)["radius"]):
            box_x=[v if i in chart["anchors"] else v+A(0,radius) for i,v in enumerate(xx[0])]
            levels=invariants(box_x,m)
            bestfile.write_text(json.dumps(dict(tape=path.name,tape_sha=sha(path),radius=box(radius),
                  state=[[number(v) for v in row] for row in xx],period=number(period),
                  level_intervals=[box(v) for v in levels],history=history,contraction=box(q)),indent=2))
        if uncertainty>10*max(vmax(dx),abs(p[25,0])):break
        xx=[[(v+dv).mid() for v,dv in zip(row,drow)] for row,drow in zip(xx,dx)]
        period=(period+p[25,0]).mid()
    flow.close()
if __name__=="__main__":run(*map(int,sys.argv[1:4]))
