"""Check the E36 branch anchor and the geometry of the two omitted closing rows."""
from verify_record import F,bounds,digest,load,root
import json

def upper_abs(x):
    return max(map(abs,bounds(x)))

def run(radius="1e-16"):
    r=F(radius);pfile=root/"family-polynomial.json";poly=load(pfile)
    nfile=root/"tight-nominal-root.json";nom=load(nfile)
    tape=root/"tight-nominal"/nom["tape"];t=load(tape)
    assert digest(tape)==nom["tape_sha"] and nom["state"]==t["predictor"] and nom["period"]==t["period"]
    assert t["distance"]==nom["radius"] and upper_abs(nom["contraction"])<1
    coefficients=poly["coefficients"];state=list(map(F,coefficients[0]))
    assert len(state)==72*28+2 and len(nom["state"])==72
    anchors={int(k):F(v) for k,v in t["exact_entrance_anchors"].items()}
    phases={int(k):F(v) for k,v in poly["exact_phase"].items()}
    assert sorted(phases)==[1,5] and all(anchors[i]==v for i,v in phases.items())
    for i,v in phases.items():
        state[i]=v;assert all(F(row[i])==0 for row in coefficients[1:])
    ref=[F(z) for row in nom["state"] for z in row]+[F(nom["period"]),F(0)]
    for i,v in anchors.items():ref[i]=v
    dist=max(abs(v-w) for v,w in zip(state,ref))+upper_abs(nom["radius"])
    assert dist<r
    levelpath=root/"family-levels.json";levels=load(levelpath)
    assert levels["nominal_tape"]==nom["tape_sha"] and levels["target_levels"]==nom["level_intervals"]
    assert levels["polynomial"]==digest(pfile) and levels["normalized_interval"]==["-1","1"]
    angular=bounds(nom["level_intervals"][1]);assert angular[0]>0 or angular[1]<0
    for key in ("phase_minor_on_32_equal_cells","minor_on_32_equal_cells"):
        assert len(levels[key])==32 and all(lo>0 or hi<0 for lo,hi in map(bounds,levels[key]))
    assert levels["phase"]==[1,5] and levels["omitted"]==[15,17]
    source=root/"signed-cover"/"71.json";sc=load(source)
    domain=root/"domain-cover"/"71.json";dc=load(domain)
    assert sc["domain_sha"]==digest(domain) and sc["polynomial"]==dc["polynomial"]==digest(pfile)
    assert sc["panel"]==dc["panel"]==71 and len(sc["cells"])==len(dc["cells"])
    cap=r;edge=F(-1)
    for c,d in zip(sc["cells"],dc["cells"]):
        record=root/"spectral-seams"/c["file"];diskfile=root/"complex-domains"/d["file"]
        v=load(record);disk=load(diskfile)
        assert digest(record)==c["sha"] and digest(diskfile)==v["disk_sha"]==d["sha"]
        assert v["panel"]==disk["panel"]==71 and v["normalized_interval"][0]==str(edge)
        b,h=F(d["center"]),F(d["halfwidth"]);assert edge==b-h and F(disk["center"])==b and F(disk["outer"])>h
        edge=b+h;assert F(v["normalized_interval"][1])==edge
        eta=F(disk["unknown_perturbation"]);assert eta>r and disk["spatial_dimension"]==3
        # Along any unit direction through a real tube point, the complex
        # residual is holomorphic for |z|<eta-r. Cauchy then bounds the
        # displacement of the actual closing image from its central image.
        central=max(map(upper_abs,v["row_upper"]))
        slope=max(map(upper_abs,disk["row_bounds"]))/(eta-r)
        cap=max(cap,central+r*slope)
    assert edge==1 and cap<F(levels["minor_allowance"])
    out=dict(polynomial=digest(pfile),root=digest(nfile),levels=digest(levelpath),closing=digest(source),
             shooting_radius=str(r),nominal_distance_upper=str(dist),closing_segment_radius=str(cap),
             minor_allowance=levels["minor_allowance"],axial_momentum_interval=list(map(str,angular)),
             scope="E36 anchor inclusion and validity of the omitted-row minor throughout this tube")
    (root/"family-anchor.json").write_text(json.dumps(out,indent=2))
    print("E36 anchor distance",float(dist),"closing segment radius",float(cap),"minor allowance",levels["minor_allowance"])

if __name__=="__main__":run()
