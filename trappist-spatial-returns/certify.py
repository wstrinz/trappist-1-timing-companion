"""Replayable finite spatial returns in the Euclidean E36 horizontal section."""
import argparse
from fractions import Fraction as F
from math import floor,log10
import bounds
import body
import modified
from spatial import HERE,score,chart,tight
from transport import save_or_replay

HORIZONS=(10**3,10**6)
RADII="1e-18 1e-12 1e-10 1e-9 1e-8 3e-8 5e-8 8e-8 1e-7 2e-7 3e-7 5e-7 7e-7 9e-7 1e-6 1.1e-6 1.14e-6"
def round_decimal(x,digits,up=False):
    assert x>0
    step=F(10)**(floor(log10(float(x)))+1-digits)
    return -(-x//step)*step if up else (x//step)*step

def encode(value):
    if isinstance(value,dict):return {str(k):encode(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [encode(t) for t in value]
    if isinstance(value,F):return str(value)
    return value

def close_barrier(model,proposal,d,n):
    # Round the physical start down first, then recertify the actual stated ball.
    free=round_decimal(proposal["start"]/d["extract"],8)
    out=round_decimal(proposal["outer"],10,True)
    check=model.evaluate(free*d["extract"],out,n)
    assert check["check"]<1 and check["energy_ratio"]<1
    check.update(free_start=free,free_outer=round_decimal(out*d["embed"],9,True))
    return check

def scalar_baseline(d,record):
    # Quadratic recurrence without an energy correction.
    result={}
    for n in HORIZONS:
        R=record["radius"]
        beta=record["beta"]
        start=round_decimal(R/(1+n*beta*R)/d["extract"],8)
        ratio=start*d["extract"]*(1+n*beta*R)/R
        assert 0<ratio<1
        result[n]=dict(free_start=start,free_outer=round_decimal(R*d["embed"],9,True),
                       outer=R,ratio=ratio)
    return result

def compare(d,records,form,quadratic=None,higher_parts=()):
    disks=[(v["radius"],v["beta"]) for v in records]
    radius,beta=disks[-1]
    results={}
    for degree in range(3,13):
        model=modified.energy(beta,radius,**form,degree=degree,disks=disks,quadratic=quadratic,
                              higher_parts=higher_parts)
        rows={n:close_barrier(model,model.optimize(n),d,n) for n in HORIZONS}
        results[degree]=rows
    best={n:max((v[n] for v in results.values()),key=lambda q:q["free_start"]) for n in HORIZONS}
    return results,best

def inputs():
    d=bounds.transport_inputs()
    body_rows=body.load_budget()
    coarse=bounds.analytic(d,F("1e-10"))
    records=[body.analytic(d,body_rows,F(r)) for r in RADII.split()]
    form=bounds.form_bounds(d,F("1.2e-6"))
    return d,coarse,records,form

def checkpoint():
    d,coarse,records,form=inputs()
    stages,best=compare(d,records,form)
    trial=next(t for t in records if t["radius"]==F("1e-8"))
    return dict(center=score["center"],chart=score["chart"],tight_tape=tight["tape_sha"],
                dimensions=[24,12],scale=bounds.SCALE,embed=d["embed"],extract=d["extract"],
                level_inverse=d["level"],event_inverse=d["event"],event_linear=d["event_linear"],
                spectral=d["spectrum"],field=d["field"],form=form,
                transport=bounds.TRANSPORT_PINS,rotation_sha=body.ROTATION_SHA,body_sha=body.BODY_SHA,
                uniform=coarse,uniform_baseline=scalar_baseline(d,coarse),disks=records,
                body_baseline=scalar_baseline(d,trial),energy_degrees=stages,results=best)

def display(result):
    for n,t in result["results"].items():
        print(n,"degree",t["degree"],"Euclidean start",float(t["free_start"]),
              "outer",float(t["free_outer"]),"strict ratio",float(t["check"]))
    for key,t in result["energy_degrees"].items():
        print("degree",key,*(float(t[n]["free_start"]) for n in HORIZONS))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    options=parser.parse_args()
    record=checkpoint()
    save_or_replay(HERE/"energy-checkpoint.json",encode(record),options.write)
    display(record)
