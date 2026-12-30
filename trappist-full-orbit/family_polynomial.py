"""Interpolate the high-precision fixed-level shooting nodes on a shared mass axis."""
from mass_curve import product
from endpoint import *

def run():
    files=[ROOT/"family-nodes"/f"{j:02}.json" for j in range(13)]
    data=[read(path) for path in files]
    target=sha(ROOT/"family-target.json")
    assert all(p["target_sha"]==target and a(p["history"][-1]["correction"])<a("1e-20") for p in data)
    nodes=[F(p["normalized_mass"]) for p in data]
    assert len(set(nodes))==13 and max(nodes)==1 and min(nodes)==-1
    cols=[]
    for z in nodes:
        poly=[F(1)];den=F(1)
        for v in nodes:
            if z!=v:poly=product(poly,v);den*=z-v
        cols.append([a(c/den) for c in poly])
    states=[[a(z) for row in p["knots"] for z in row]+[a(p["period"]),a(p["angle"])] for p in data]
    coef=(M(cols).transpose()*M(states)).tolist()
    for i in phase:
        coef[0][i]=X[0][i]
        for row in coef[1:]:row[i]=A(0)
    dst=ROOT/"family-polynomial.json"
    dst.write_text(json.dumps(dict(parameter_size="1e-8",nodes=list(map(str,nodes)),target_sha=target,
        node_sha=[sha(p) for p in files],coefficients=[[number(v) for v in row] for row in coef],
        exact_phase={str(i):seed["knots"][0][i] for i in phase},role="numerical proposal only")))
    print("degree",len(nodes)-1,"last coefficient",float(max(z.abs_upper() for z in coef[-1])),flush=True)
if __name__=="__main__":run()
