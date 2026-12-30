"""Construct and screen a shared-mass polynomial shooting predictor."""
from endpoint import *

def product(poly,z):
    ans=[-z*v for v in poly]+[F(0)]
    for i,v in enumerate(poly):ans[i+1]+=v
    return ans

def run():
    # Use symmetric well-separated solved nodes. The remaining corrected
    # masses and four additional interior values are checks of the proposal.
    data={F(0):[v for row in X for v in row]+[T,A(0)]};hashes={"0":score["center"]}
    for sgn in (-1,1):
        for path in sorted((ROOT/f"centers-{sgn:+}").glob("*.json")):
            p=read(path);z=F(p["mass_offset"])/F("1e-8")
            data[z]=[a(v) for row in p["knots"] for v in row]+[a(p["period"]),a(p["angle"])]
            hashes[str(z)]=sha(path)
    nodes=[F(z) for z in ("-1","-.63","-.15","0",".15",".63","1")]
    assert all(z in data for z in nodes)
    pol=M(len(nodes),len(nodes))
    for j,z in enumerate(nodes):
        coef=[F(1)];den=F(1)
        for y in nodes:
            if y!=z:coef=product(coef,y);den*=z-y
        for i,v in enumerate(coef):pol[i,j]=a(v/den)
    coef=(pol*M([data[z] for z in nodes])).tolist()
    # Preserve the exact entrance phase coordinates as constants in the
    # proposal even if decimal candidate serialization rounded their digits.
    for i in phase:
        coef[0][i]=X[0][i]
        for row in coef[1:]:row[i]=A(0)
    proposal=ROOT/"mass-polynomial.json"
    proposal.write_text(json.dumps(dict(parameter_size="1e-8",nodes=list(map(str,nodes)),
           node_sha=[hashes[str(z)] for z in nodes],coefficients=[[number(v) for v in row] for row in coef],
           exact_phase={str(i):seed["knots"][0][i] for i in phase},role="numerical proposal only")))
    coeff=[[a(v) for v in row] for row in read(proposal)["coefficients"]]
    for i in phase:coeff[0][i]=X[0][i]
    probe=Probe(6);border=Border();report=[];zero=[A(0)]*28
    for z in sorted(set(data)|{F(v) for v in ("-.815","-.39",".39",".815")}):
        v=coeff[-1]
        for row in reversed(coeff[:-1]):v=[x+a(z)*y for x,y in zip(row,v)]
        x=[v[j*28:(1+j)*28] for j in range(72)];mm=m[:];mm[3]+=a(z)*delta
        angle=v[-1];period=v[-2];defects=[]
        for k,row in enumerate(x):
            y,_=probe(k,row,mm,period,zero)
            if k==71:y=rot(y,angle.cos(),angle.sin())
            defects.append([p-q for p,q in zip(y,x[(k+1)%72])])
        levels=[p-q for p,q in zip(invariants(x[0],mm),invariants(X[0],m))]
        dx,dt,da=border.solve(defects,levels)
        report.append(dict(normalized_mass=str(z),training_node=z in nodes,
                    gap_to_numerical_center=number(max(abs(y-w) for y,w in zip(v,data[z]))) if z in data else None,
                    maximum_seam=number(vmax(defects)),preconditioned_max=number(max(vmax(dx),abs(dt),abs(da)))))
    probe.close()
    (ROOT/"polynomial-screen.json").write_text(json.dumps(dict(polynomial_sha=sha(proposal),trials=report),indent=2))
    print("withheld preconditioned maximum",max(float(A(s["preconditioned_max"])) for s in report if not s["training_node"]),flush=True)
if __name__=="__main__":run()
