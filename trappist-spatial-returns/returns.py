"""Final spatial finite-return certificate. Run with --full to replay the archived columns."""
import argparse
import hashlib
from fractions import Fraction as F
from spatial import HERE,score,chart,tight,pinned
import bounds
import body
import primitive
import modified
import certify
import independent
from transport import save_or_replay

CHECKPOINT="f9e630fe0206567ad61fff0fec38dcfd08f6a278ba232312e2046ffeb2e94134"
RADII="1e-10 1e-8 1e-7 5e-7 1e-6 2e-6 3e-6 4e-6 5e-6 6e-6 7e-6 8e-6 9e-6 1e-5 1.05e-5"
SOURCE=("spatial.py","metric.py","transport.py","field.py","complex_field.py","independent.py",
        "moving.py","body.py","bounds.py","homological.py","modified.py","quadratic.py",
        "primitive.py","certify.py","returns.py")

def physical_parameters(d):
    prepared=primitive.prepare(d)
    rows,h,q=prepared
    disks=[primitive.disk(d,prepared,F(s)) for s in RADII.split()]
    parts=[[(t["radius"],t[k]) for t in disks] for k in ("transported_lift","higher_integral","short_event")]
    form=bounds.form_bounds(dict(d,field=h),F("1.2e-4"))
    form["form_derivative"]=min(form["form_derivative"],q["form_derivative"])
    return h,q,disks,parts,form

def replay(full=False):
    if not __debug__:raise RuntimeError("Run with enabled assertions")
    cp=pinned(HERE/"energy-checkpoint.json",CHECKPOINT)
    assert cp["center"]==score["center"] and cp["tight_tape"]==tight["tape_sha"]
    assert cp["transport"]==bounds.TRANSPORT_PINS and cp["rotation_sha"]==body.ROTATION_SHA
    assert cp["body_sha"]==body.BODY_SHA and cp["scale"]==bounds.SCALE
    if full:
        from transport import measures
        from moving import moving_gains
        rotation=pinned(HERE/"rotations.json",body.ROTATION_SHA)
        for block,pin in bounds.TRANSPORT_PINS.items():
            gains=measures(block)
            assert gains==pinned(HERE/(block+"-transport.json"),pin)
            assert moving_gains(block,gains)==rotation[block]
        assert body.build_budget(bounds.transport_inputs())==pinned(HERE/"body-gains.json",body.BODY_SHA)
        assert certify.encode(certify.checkpoint())==cp
        modified._check_majorants()
        print("All signed transport, rotation, and first energy checkpoint records match.",flush=True)
    comparison=independent.run(compare=full)
    if full:
        assert comparison["ambient_entries"]==[28**2,14**2]
        assert comparison["oblique_entries"]==[24**2,12**2]
    print("Reduction",comparison,flush=True)
    d=bounds.transport_inputs()
    h,q,disks,parts,form=physical_parameters(d)
    stages,best=certify.compare(d,disks,form,q["beta2"],parts)
    for n,witness in best.items():
        assert witness["check"]<1 and witness["free_start"]*d["extract"]==witness["start"]
        assert witness["free_outer"]>=witness["outer"]*d["embed"]
        assert witness["free_start"]>=F(cp["results"][str(n)]["free_start"])
        control=next(rec for rec in disks if rec["radius"]>=witness["outer"])
        outer=witness["outer"]
        witness.update(lifted_outer=certify.round_decimal(outer*control["lifted"],9,True),
                       trajectory_pad=certify.round_decimal(outer*control["trajectory"],9,True),
                       adjustment=certify.round_decimal(outer*control["event"],9,True),
                       control_radius=control["radius"])
        assert witness["adjustment"]<h["event_domain"] and outer*control["endpoint"]<F("1e-5")
    comparison={k:v for k,v in comparison.items() if k not in ("ambient_entries","oblique_entries")}
    return dict(center=score["center"],chart=score["chart"],period=tight["period"],
        nominal_radius=tight["radius"],tight_tape=tight["tape_sha"],masses=chart["masses"],
        lambda_reference=chart["lambda_reference"],coordinate_norm="Euclidean horizontal free coordinates",
        dimensions=[24,12],levels=["H","Jx","Jy","Jz"],event=["time","clockwise axial angle"],
        panels=72,scale=bounds.SCALE,embed=d["embed"],extract=d["extract"],
        spectral=d["spectrum"],level_inverse=d["level"],event_inverse=d["event"],
        comparison=comparison,checkpoint=CHECKPOINT,field=h,form=form,quadratic=q,
        disks=disks,energy_degrees=stages,results=best,
        sources={f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in SOURCE})

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--full",action="store_true",help="Also recompute all signed transitions and independent chart comparisons.")
    parser.add_argument("--write",action="store_true",help="Save the regenerated numerical record.")
    args=parser.parse_args()
    report=replay(args.full)
    save_or_replay(HERE/"certificate.json",certify.encode(report),args.write)
    certify.display(report)
