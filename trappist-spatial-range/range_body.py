"""Uniform Kepler rotation comparison for the linear and adjoint solutions."""
from fractions import Fraction as F
from flint import arb as A, ctx
from range_frames import a, cap

I=range(7)

def primary_data(h):
    m=list(map(a,h["masses"]))
    r=list(map(a,h["star"]))
    R=list(map(a,h["outer"]))
    sep=[list(map(a,row)) for row in h["pair"]]
    pn=a(h["pn1"])
    length=[size((R[i],a(h['speed'][i]))) for i in I]
    extra=[sum(m[j]/sep[i][j]**2 for j in I if i!=j)+sum(m[j]/r[j]**2 for j in I)
           +a(h["pn0"]) for i in I]
    H=[]
    for i in I:
        row=[pn+2*m[j]/r[j]**3 for j in I]
        for j in I:
            if j!=i:
                value=2*m[j]/sep[i][j]**3
                row[i]+=value
                row[j]+=value
        H.append(row)
    return m,r,R,sep,length,extra,H,a(h["excess"])

def size(values):
    return sum(v*v for v in values).sqrt().upper()

def comparison(d,motion,parts=16):
    ctx.prec=144
    h=a("1.05")
    m,r,R,sep,length,extra,H,tail=primary_data(d["field"])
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
    linear=[]
    for j in range(73):
        pl=[list(map(a,row)) for row in motion["planar"][j]]
        ve=[list(map(a,row)) for row in motion["normal"][j]]
        u,v=[row[0] for row in pl],[row[2] for row in pl]
        du,dv=([max(p[k].upper(),q[k].upper()) for p,q in zip(pl,ve)] for k in (1,3))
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
            all_u=min(size([length[i]*u[i]+eu[i] for i in I]),(growth*a(d["prefix"][j])).upper())
            all_v=min(size([length[i]*v[i]+ev[i] for i in I]),(growth*a(d["suffix"][j])).upper())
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
        linear.append(str(cap(all_u)))
        weight=h*(1 if j in (0,72) else 2)/parts
        rows.append([[str(cap(weight*w)) for w in seq] for seq in (ambient,projected)])
    return dict(parts=parts,rows=rows,linear=linear)


