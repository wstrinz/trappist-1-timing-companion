"""Independent exact-rational level obstruction for the affine predictor."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json
if not __debug__:raise RuntimeError("Replay requires Python assertions enabled")

root=Path(__file__).resolve().parent
old=root.parent/"trappist-mass-continuation"/"inputs"
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
score=read(root/"inputs/score36.json")
assert sha(old/"center35-proposal.json")==score["center"] and sha(old/"chart35-proposal.json")==score["chart"]
x=list(map(F,read(old/"center35-proposal.json")["knots"][0]))
mass=list(map(F,read(old/"chart35-proposal.json")["masses"]))
dx=list(map(F,read(root/"predictor.json")["knot_slope"][0]))
assert dx[1]==dx[5]==0 and len(x)==len(dx)==28
rho=F(score["rho"])

def angular(m,z):
    total=1+sum(m)
    q,v=z[:14],z[14:]
    mean=lambda a:[sum(mm*a[2*i+k] for i,mm in enumerate(m))/total for k in (0,1)]
    b=mean(v);c=mean(q)
    J=sum(mm*(q[2*i]*(v[2*i+1]-b[1])-q[2*i+1]*(v[2*i]-b[0])) for i,mm in enumerate(m))
    grad=sum(mm*(abs(v[2*i]-b[0])+abs(v[2*i+1]-b[1])+abs(q[2*i]-c[0])+abs(q[2*i+1]-c[1])) for i,mm in enumerate(m))
    rem=2*sum(m)*(1+sum(m)/total)*rho**2
    return J,grad,grad*rho+rem

J,g0,e0=angular(mass,x)
out=[]
for s in (-1,1):
    mu=s*F("1e-8");m=mass[:];m[2]+=mu
    y=[v+mu*d for v,d in zip(x,dx)]
    value,g,e=angular(m,y)
    shift=value-J
    floor=abs(shift)-e0-e
    # For the nominal bordered linear solve its J row reads
    # grad(J)_0 delta_x0 = -(J_trial-J_exact). All other signed rows can
    # affect this solution only within that exact affine hyperplane.
    correction_floor=(abs(shift)-e0)/g0
    assert floor>0 and correction_floor>rho>F(score["exact_contraction_slack"])
    out.append(dict(sign=s,mass=str(m[2]),center_J_defect=str(shift),
                    full_trial_J_separation_lower=str(floor),
                    bordered_correction_lower=str(correction_floor),
                    correction_lower_display=float(correction_floor)))
file=root/"angular-witness.json"
file.write_text(json.dumps(dict(rho=str(rho),nominal_gradient_one_norm=str(g0),
                               predictor_sha=sha(root/"predictor.json"),endpoints=out),indent=2))
print([(r["sign"],float(F(r["full_trial_J_separation_lower"])),r["correction_lower_display"]) for r in out])
