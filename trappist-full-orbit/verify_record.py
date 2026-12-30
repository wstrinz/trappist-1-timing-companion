"""Quick standard-library integrity check for the published regional record and witnesses."""
import hashlib
import json
import sys
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

root=Path(__file__).resolve().parent
def load(path):return json.loads(path.read_bytes())
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def load_with_digest(path):
    raw=path.read_bytes()
    return json.loads(raw),hashlib.sha256(raw).hexdigest()

def load_pinned(path,expected):
    doc,pin=load_with_digest(path)
    assert pin==expected
    return doc

def covers_interval(intervals,left,right):
    assert left<right
    edge=left
    for a,b in sorted(intervals):
        assert a<b
        if a>edge:break
        edge=max(edge,b)
        if edge>=right:return True
    return False

@lru_cache(maxsize=1)
def mixed_solver_control():
    path=root/"binary64-wide-column-controls.json";rec=load(path)
    assert rec["columns"]==30 and rec["normal"]["columns"]==14 and rec["rectangles"]==4000
    sources={"binary":"binary64-wide-column-flow","builder":"binary64_columns.py",
             "extended_control":"directed-column-controls.json","arithmetic_test":"directed_arithmetic_check.cpp",
             "graph":"adm-2.graph","model":"node-models/06.json","polynomial":"family-polynomial.json",
             "reference":"family-columns/planar-13-1e-16-16-40/71/006.json"}
    for key,file in sources.items():assert rec[key]==digest(root/file)
    assert rec["normal"]["reference"]==digest(root/"family-columns/normal-13-1e-16-14-32/71/006.json")
    assert rec["normal"]["odd_graph"]==digest(root/"odd-graph-controls.json")
    return digest(path)
def bounds(text):
    t=text.strip("[]")
    if t.startswith("+/- "):
        radius=F(t[4:]);return -radius,radius
    parts=t.split(" +/- ")
    center=F(parts[0]);radius=F(parts[1]) if len(parts)>1 else F(0)
    return center-radius,center+radius

@lru_cache(maxsize=128)
def nodal_cheb_norm(nodes):
    assert nodes[0]==1 and nodes[-1]==-1 and max(map(abs,nodes))==1 and len(set(nodes))==len(nodes)
    assert all(x==-y for x,y in zip(nodes,reversed(nodes)))
    # Multiply the nodal factors directly in the Chebyshev basis.
    coeff=[F(1)]
    for x in nodes:
        new=[-x*v for v in coeff]+[F(0)]
        new[1]+=coeff[0]
        for j,v in enumerate(coeff[1:],1):
            new[j-1]+=v/2;new[j+1]+=v/2
        coeff=new
    return sum(map(abs,coeff))

@lru_cache(maxsize=128)
def monomial_remainder_bounds(nodes,degree):
    n=len(nodes);omega=[F(1)]
    for x in nodes:
        omega=[a-x*b for a,b in zip([F(0),*omega],[*omega,F(0)])]
    assert len(omega)==n+1 and omega[-1]==1
    norm=nodal_cheb_norm(nodes);result=[]
    for j in range(n,degree+1):
        remainder=[F(0)]*j+[F(1)];quotient=[F(0)]*(j-n+1)
        for i in reversed(range(j-n+1)):
            lead=remainder[n+i];quotient[i]=lead
            for k,v in enumerate(omega):remainder[i+k]-=lead*v
        assert not any(remainder[n:])
        # The degree < n remainder interpolates z^j on these exact nodes.
        assert all(sum(v*x**i for i,v in enumerate(remainder[:n]))==x**j for x in nodes)
        result.append(norm*sum(map(abs,quotient)))
    return tuple(result)

@lru_cache(maxsize=128)
def real_interpolation_factor(nodes,r):
    assert r>1
    denominator=r if 0 in nodes else F(1)
    for x in nodes:
        if x>0:denominator*=r*r-x*x
    return r*nodal_cheb_norm(nodes)/((r-1)*denominator)

def signed_domains(k,source,record):
    canonical=load(source);rs=load(record)
    assert rs["panel"]==canonical["panel"]==k and rs["domain_sha"]==digest(source)
    assert rs["polynomial"]==canonical["polynomial"] and rs["normalized_interval"]==["-1","1"]
    old={(F(c["center"]),F(c["halfwidth"])):c for c in canonical["cells"]}
    edge=F(-1);cells=[]
    for c in rs["cells"]:
        b,h=F(c["center"]),F(c["halfwidth"]);assert h>0 and b-h==edge;edge=b+h
        fp=root/"spectral-seams"/c["file"];v=load(fp)
        assert digest(fp)==c["sha"] and v["panel"]==k and list(map(F,v["normalized_interval"]))==[b-h,b+h]
        if "disk_file" in v:
            path=root/"complex-domains"/v["disk_file"];d=load(path)
            assert digest(path)==v["disk_sha"] and d["polynomial"]==rs["polynomial"] and d["panel"]==k
            assert d["controls"]==digest(root/"complex-controls.json") and d["graph"]==digest(root/"adm-3.graph")
            assert d["spatial_dimension"]==3 and d["scope"].startswith("Seam rows only on the entire complex disk")
            outer=F(d["outer"])-abs(b-F(d["center"]))
            assert outer==F(v["effective_disk_radius"]) and outer>h
        else:
            origin=old[b,h];path=root/"complex-domains"/origin["file"];d=load(path)
            assert v["disk_sha"]==origin["sha"]==digest(path) and F(d["center"])==b
            outer=F(d["outer"])
        nodes=tuple((F(name[3:-5].replace("_","/"))-b)/h for name,_ in v["points"])
        factor=real_interpolation_factor(nodes,outer/h)
        assert factor==F(v["interpolation_remainder_factor"])
        physical=[w for j,w in enumerate(d["row_bounds"]) if j%3!=2]
        assert len(physical)==len(v["remainder"])==28
        assert all(bounds(t)[1]>=factor*bounds(w)[1] for t,w in zip(v["remainder"],physical))
        cells.append((b,h,c,v))
    assert edge==1
    return cells

def check(name):
    cert=load(root/name);h=F(cert["mass_halfwidth"]);m0=F("0.000013073")
    assert F(cert["mass_center"])==m0 and cert["panels"]==72 and h>0
    assert list(map(F,cert["mass_interval"]))==[m0-h,m0+h]
    lo,hi=bounds(cert["omitted_minor"]);assert hi<0 or lo>0
    existence=root/cert["root_file"];stability=root/cert["metric_file"]
    assert digest(existence)==cert["root_certificate"] and digest(stability)==cert["metric_certificate"]
    ex=load(existence);met=load(stability)
    assert ex["center"]==met["center"]==cert["center"]
    assert any(bounds(x["q"])[1]<1 and bounds(x["slack"])[0]>0 and bounds(x["width"])[0]>=h
               for x in ex["uniform_existence"])
    assert F(met["mass_halfwidth"])>=h and all(bounds(met["trials"][-1][k])[0]>0 for k in ("planar_floor","vertical_floor"))
    assert all(digest(root/"extended-tapes"/n)==v for n,v in met["tapes"].items())
    if "tapes" in ex:assert ex["tapes"]==[digest(root/"affine-cell"/f"{k:02}.json") for k in range(72)]
    print("72-panel existence and two stability records match, mass halfwidth",float(h))
    for sign in (-1,1):
        for n in (1,72):
            p=load(root/f"gate-{n}-{sign:+}.json")
            assert p["panels"]==([71] if n==1 else list(range(72)))
            for k in p["panels"]:
                tape=root/"endpoint-tapes"/f"{k:02}-{sign:+}.json"
                assert p["hashes"][str(k)]==digest(tape)
                assert load(tape)["predictor_sha"]==digest(root/"predictor.json")
            l,u=bounds(p["preconditioned_rows"]["E36_period"]["signed"])
            assert (l>0 or u<0) and min(abs(l),abs(u))>bounds(p["nominal_slack"])[1]
        print("affine witness masses",sign,"all 72 tape hashes and signed period inequality match")

def corrected():
    for node in (0,12):
        p=load(root/f"corrected-gate-{node:02}.json")
        c=load(root/f"corrected-J-{node:02}-00.json")
        node_sha=digest(root/"family-nodes"/f"{node:02}.json")
        assert p["node_sha"]==c["node_sha"]==node_sha
        assert c["native"]==digest(root/"native-controls.json")
        assert p["preconditioner_norm_sha"]==digest(root/"bordered-score.json")
        assert bounds(p["signed_action_upper"])[1]<F(p["historical_slack"])
        assert bounds(c["lower"])[0]>1 and c["excludes_sup_norm_contraction"]
        assert len(p["tape_sha"])==72
        for k,v in enumerate(p["tape_sha"]):
            path=root/"corrected-tapes"/f"{node:02}"/f"{k:02}.json"
            assert digest(path)==v and load(path)["node_sha"]==node_sha
        print("corrected endpoint",node,"72 point tapes, signed action and inverse-column failure match")

def family_points():
    poly=digest(root/"family-polynomial.json");ctrl=digest(root/"native-controls.json")
    target=digest(root/"tight-nominal-root.json")
    center=F("0.000013073");step=F(load(root/"family-polynomial.json")["parameter_size"])
    paths=[root/f"family-{kind}-forcing-{j:02}.json" for kind,j in
           (("endpoint",12),("join",8),("join",6),("join",4),("endpoint",0))]
    samples=set();pins=[digest(root/"node-models"/f"{i:02}.json") for i in range(13)]
    for path in paths+sorted((root/"family-point-forcing").glob("*.json")):
        d=load(path);s=F(d["normalized_mass"])
        assert (d["polynomial"],d["levels"],d["panels"])==(poly,target,72)
        assert abs(s)<=1 and F(d["mass_ratio"])==center+s*step
        if path in paths:samples.add(s)
        if "node" in d:
            node=d["node"];ref=root/"family-nodes"/f"{node:02}.json"
            assert F(load(ref)["normalized_mass"])==s and pins[node]==d["model"]
        else:
            inv=root/"family-inverse-p36-ellipse-2_1.json"
            assert digest(inv)==d["model_inverse"] and load(inv)["samples"]==pins and load(inv)["certified"]
        if "seams" in d:
            assert len(d["seams"])==72 and d["native"]==ctrl
            for k,(name,pin) in enumerate(d["seams"]):
                assert name==f"{k:02}-{s.numerator}_{s.denominator}.json"
                fp=root/"spectral-points"/poly/name;t=load(fp)
                assert digest(fp)==pin and (t["panel"],F(t["normalized_mass"]),t["polynomial"],t["native"])==(k,s,poly,ctrl)
        else:
            assert abs(s)==1 and len(d["tapes"])==72 and d["reference"]==digest(ref)
            for k,(tape,cover,disk) in enumerate(d["tapes"]):
                fp=root/"corrected-tapes"/f"{node:02}"/f"{k:02}.json";t=load(fp)
                assert digest(fp)==tape and (t["panel"],t["native"],t["node_sha"])==(k,ctrl,d["reference"])
                cp=root/"domain-cover"/f"{k:02}.json";assert digest(cp)==cover
                cell,=[c for c in load(cp)["cells"] if abs(F(c["center"])-s)<=F(c["halfwidth"])]
                assert disk==cell["sha"]==digest(root/"complex-domains"/cell["file"])
        cap=bounds(d["signed_defect_upper"])[1];assert cap>=0
        print("72-panel point correction",s,"upper bound",float(cap))
    assert samples=={F(-1),F(-1,2),F(0),F(1,2),F(1)}

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    args=[v for v in sys.argv[1:] if v not in ("--corrected","--family-points")]
    check(args[0] if args else "regional-certificate.json")
    if "--corrected" in sys.argv[1:]:corrected()
    if "--family-points" in sys.argv[1:]:family_points()
