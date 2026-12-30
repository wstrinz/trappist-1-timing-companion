"""Full-range contraction budget consumed by the physical closing and level equations."""
from verify_record import root,digest,load,bounds,F
import json

def run():
    weights=root/"closing-green.json";g=load(weights)
    ellipse=root/"family-inverse-p36-ellipse-2_1.json";ep=load(ellipse)
    assert g["ellipse"]==digest(ellipse) and ep["certified"] and ep["ellipse_ratio"]=="2"
    assert len(g["samples"])==g["N"]+1
    assert all(digest(root/"closing-green"/str(g["N"])/f"{i:03}.json")==p for i,p in enumerate(g["samples"]))
    f=root/"family-forcing/71-0-1-128/result.json";y=load(f)
    assert y["panels"]==[71] and y["levels"] and y["normalized_interval"]==["-1","1"] and y["ellipse"]==g["ellipse"]
    cover=root/"signed-cover/71.json";sc=load(cover);cell,=sc["cells"]
    levels=root/"family-levels.json"
    assert y["sources"]==[[71,digest(cover),cell["sha"]],[72,digest(levels)]]
    dfile=root/"family-columns/planar-37-1e-16-16-40/71/bound.json";d=load(dfile)
    lfile=root/"family-level-derivatives.json";l=load(lfile)
    anchorfile=root/"family-anchor.json";anchor=load(anchorfile);r=F(anchor["shooting_radius"])
    assert F(d["state_radius"])==F(l["radius"])==r and d["models"]==l["models"]==ep["samples"]
    assert d["normalized_interval"]==l["normalized_interval"]==["-1","1"]
    assert d["panel"]==71 and d["mode"]=="planar" and len(d["tapes"])==37
    assert d["polynomial"]==l["polynomial"]==anchor["polynomial"]==sc["polynomial"]
    assert anchor["levels"]==digest(levels) and anchor["closing"]==digest(cover)
    assert all(digest(dfile.parent/f"{i:03}.json")==p for i,p in enumerate(d["tapes"]))
    assert all(digest(f.parent/f"{i:03}.json")==p for i,p in enumerate(y["node_pins"]))
    upper=lambda x:bounds(x)[1]
    bc,bl=upper(g["close"]),upper(g["level"])
    Y=upper(y["model_midpoint_action"])+bc*upper(y["seam_remainder"])+bl*upper(y["level_remainder"])
    q=bc*max(map(upper,d["row_error"]))+bl*max(map(upper,l["row_upper"]))
    margin=(1-q)*r-Y
    result=dict(mass_range=["0.000013063","0.000013083"],radius=str(r),signed_defect_upper=str(Y),
                derivative_contribution_upper=str(q),remaining_radius=str(margin),passed=margin>0,
                inverse=digest(weights),signed_forcing=digest(f),physical_jacobian=digest(dfile),
                physical_levels=digest(lfile),anchor=digest(anchorfile),
                scope="Panel 71 and both invariant rows. The other 71 panels must fit within the remaining margin.")
    (root/"full-range-closing-gate.json").write_text(json.dumps(result,indent=1))
    print("actual closing and level block, full-range Y",float(Y),"q",float(q),"remaining radius",float(margin),flush=True)

if __name__=="__main__":run()
