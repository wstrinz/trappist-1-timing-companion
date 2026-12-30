"""Motion-adapted, analytic return majorants. All numerical proof bounds use Arb."""
from fractions import Fraction as F
from spatial import a,A,ctx,nominal,HERE,pinned
import field
from bounds import up, lift, supersolution
from transport import rounded

ROTATION_SHA="3ab5a1f11f156b79c943fe35338ac6ef00465148e0669a3d31dc4bdacff2ca26"
BODY_SHA="04cf5c03cc6d1321e7fa1d27f72bf10b8618558f162daf49bbea4b244b734889"

def load_budget():
    doc=pinned(HERE/"body-gains.json",BODY_SHA)
    assert doc["parts"]==16 and len(doc["rows"])==73
    return [[list(map(F,seq)) for seq in row] for row in doc["rows"]]
I=range(7)

def size(values):
    return sum(v*v for v in values).sqrt().upper()

def poly(coeffs,z):
    return coeffs[0]+z*(coeffs[1]+z*coeffs[2])

def primary_data(d):
    h=d["field"]
    raw=field.certify(h["pad"])
    m=list(map(a,raw["masses"]))
    r=list(map(a,raw["star"]))
    R=list(map(a,raw["outer"]))
    sep=[list(map(a,row)) for row in raw["pair"]]
    pn=a(raw["pn1"])
    speed=(1+sum(m))*a("1.024")
    length=[size((R[i],speed)) for i in I]
    extra=[sum(m[j]/sep[i][j]**2 for j in I if i!=j)+sum(m[j]/r[j]**2 for j in I)
           +a(raw["pn0"]) for i in I]
    # Deviations from the seven central Kepler Jacobians, including recoil.
    H=[]
    for i in I:
        row=[pn+2*m[j]/r[j]**3 for j in I]
        for j in I:
            if j!=i:
                value=2*m[j]/sep[i][j]**3
                row[i]+=value
                row[j]+=value
        H.append(row)
    # The spatial tube is complex. Use the real-center complex Newtonian
    # Hessian, then add all other terms on the validated complex pad.
    tail=a(h["second"]-raw["second"]+raw["pn2"])/2
    assert tail>0
    return m,r,R,sep,length,extra,H,tail

def build_budget(d,parts=16):
    ctx.prec=128
    motion=pinned(HERE/"rotations.json",ROTATION_SHA)
    h=nominal()[1].upper()/144
    m,r,R,sep,length,extra,H,tail=primary_data(d)
    HT=list(map(list,zip(*H)))
    log=a(d["field"]["log"])
    logs=[(1+2/x**3)/2 for x in r]
    steps=[]
    for j in range(1,parts+1):
        t=h*j/parts
        E=[(t*L).exp().upper() for L in logs]
        integral=[((v-1)/L).upper() for v,L in zip(E,logs)]
        steps.append(((log*t).exp().upper(),E,integral))
    def envelope(coeff,rem,coupling):
        # Bound the two-sided variation from the nearest knot in each body.
        E,J=steps[-1][1:]
        def forcing(v):
            return [(coeff[i]*extra[i]+sum(coupling[i][j]*(length[j]*coeff[j]+v[j]) for j in I)).upper() for i in I]
        v=rem
        for _ in range(20):
            force=forcing(v)
            trial=[(E[i]*rem[i]+J[i]*force[i]).upper() for i in I]
            if all(trial[i]<v[i] for i in I):return force
            v=[(u*a("1.000001")+a("1e-20")).upper() for u in trial]
        raise ValueError("body comparison failed")
    rows=[]
    for j in range(73):
        pl=[list(map(a,row)) for row in motion["planar"][j]]
        ve=[list(map(a,row)) for row in motion["normal"][j]]
        u,v=[row[0] for row in pl],[row[2] for row in pl]
        du,dv=([max(p[k],q[k]) for p,q in zip(pl,ve)] for k in (1,3))
        fu,fv=envelope(u,du,H),envelope(v,dv,HT)
        tangential=[u[i]*R[i] for i in I]
        # Coefficients of the integrated envelopes in the post-linear
        # displacement divided by the input radius, pulled back to knot j.
        ambient=[A(0)]*3
        projected=[A(0)]*3
        for growth,E,J in steps:
            eu=[(E[i]*du[i]+J[i]*fu[i]).upper() for i in I]
            ev=[(E[i]*dv[i]+J[i]*fv[i]).upper() for i in I]
            U=[tangential[i]+eu[i] for i in I]
            V=[v[i]*R[i]+ev[i] for i in I]
            all_u=min(size([length[i]*u[i]+eu[i] for i in I]),growth*a(d["prefix"][j]))
            all_v=min(size([length[i]*v[i]+ev[i] for i in I]),growth*a(d["suffix"][j]))
            for k in range(3):
                def square(b,slope):
                    return (b*b,2*b*slope,slope*slope)[k]
                central=[3*square(U[i],growth)/r[i]**4 for i in I]
                recoil=sum(m[i]*central[i] for i in I)
                mutual=[recoil+sum(3*m[l]*square(U[i]+U[l],2*growth)/sep[i][l]**4
                                   for l in I if i!=l) for i in I]
                other=tail*square(all_u,growth)
                raw=size([central[i]+mutual[i] for i in I])+other
                contracted=sum(V[i]*(central[i]+mutual[i]) for i in I)+all_v*other
                if k==0:
                    # The pure tangential second variation of q/|q|^3 is
                    # radial and pairs to zero with the tangential adjoint.
                    contracted-=sum(v[i]*R[i]*3*tangential[i]**2/r[i]**4 for i in I)
                assert contracted>0
                ambient[k]+=growth*raw
                projected[k]+=contracted
        weight=h*(1 if j in (0,72) else 2)/parts
        rows.append([[rounded(weight*w) for w in seq] for seq in (ambient,projected)])
    return dict(parts=parts,rows=rows)

def analytic(d,body,r):
    """First-exit bound from the scalar body comparison polynomials."""
    h=d["field"]
    v,D=lift(r,d["embed"],d["level"],h["levels2"])
    raw_force=[]
    projected=F(0)
    C=[]
    for j,(row,terms) in enumerate(zip(d["segments"],body,strict=True)):
        b,g=terms
        earlier=up(row[0]*D+sum(y*f for y,f in zip(row[:-1],raw_force)))
        # c > earlier + b0 + b1*r*c + b2*r²*c²
        gap=1-b[1]*r
        if gap<=0:raise ValueError("linear part of body inclusion")
        c=supersolution((earlier+b[0])/gap,b[2]*r*r/gap)
        assert c>earlier+poly(b,r*c)
        C.append(c)
        raw_force.append(poly(b,r*c))
        projected+=poly(g,r*c)
    tube=up(d["growth"]*max(y+r*c for y,c in zip(d["prefix"],C)))
    if tube*r>=h["pad"]:raise ValueError("complex domain")
    before=up(d["prefix"][-1]+r*C[-1])
    event=up(d["event_suffix"][0]*D+sum(w*b for w,b in zip(d["event_suffix"],raw_force)))
    H=h["event2_blocks"]
    def short(w):
        return H[0][0]*before**2/2+field.norm2(H[0][1:])*before*w+h["event2"]*w*w/2
    w=d["event_linear"]+r*event
    for _ in range(30):
        w=up(d["event_linear"]+r*(event+d["event"]*short(w)))+F(1,10**15)
        if w>d["event_linear"]+r*(event+d["event"]*short(w)):break
    else:raise ValueError("signed event inclusion")
    ratio=d["event"]*h["event2"]*r*field.norm2((before,w))
    endpoint=up(before+r*short(w))
    if max(before,w)*r>=h["event_domain"] or ratio>=1 or endpoint*r>=F("1e-6"):
        raise ValueError("section re-entry")
    lift_term=up(d["suffix"][0]*D)
    event_term=up(d["extract"]*short(w))
    return dict(radius=r,beta=up(lift_term+projected+event_term),lifted=v,trajectory=tube,
                terminal=before,event=w,event_contraction=up(ratio),endpoint=endpoint,
                lift_beta=lift_term,integral_beta=up(projected),event_beta=event_term,
                largest_nonlinear_displacement=up(max(C)*r))

if __name__=="__main__":
    from bounds import transport_inputs
    from transport import save_or_replay
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    options=parser.parse_args()
    data=transport_inputs()
    result=build_budget(data)
    save_or_replay(HERE/"body-gains.json",result,options.write)
    rows=[[list(map(F,seq)) for seq in row] for row in result["rows"]]
    for power in range(14,5,-1):
        try:proof=analytic(data,rows,F(1,10**power))
        except ValueError as exc:
            print("first failed exponent",power,exc);break
        print(power,{k:float(v) for k,v in proof.items()})
