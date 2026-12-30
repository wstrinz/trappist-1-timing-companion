"""Independent rational check of the two published finite-return barriers.

Use direct polynomial composition and scalar flow powers, without FLINT,
NumPy, the generating routines, or the optimization code.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

HERE=Path(__file__).resolve().parent
PIN="1c48e636dad91e208bc35baf5e85bff88d45e91cf621cf588ce7ebaa50b46917"

def require(ok,message):
    if not ok:raise ValueError(message)

def checked(path,pin):
    data=path.read_bytes()
    require(sha256(data).hexdigest()==pin,"corrupt record "+str(path))
    return json.loads(data)

def upward(x):
    require(x>=0,"negative upper bound")
    return F(-(-x*10**36//1),10**36)

def polynomial(coeff,x):
    return sum(a*x**i for i,a in enumerate(coeff))

def average_inverse(x):
    require(0<x<3,"outside the checked range for sine")
    # Truncate after a negative term. All omitted pairs have positive sum.
    lower=sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(14))
    require(lower>0,"averaging denominator")
    return upward(x/lower)

def flow_known(z,m):
    # Table [t^j x^i] of the time-t scalar flow, from Y' = sum z_k Y^k.
    # The product table uses only the already computed t-slices.
    powers=[[[F(0)]*(m+1) for _ in range(m)] for _ in range(m)]
    powers[1][0][1]=F(1)
    for j in range(m-1):
        for k in range(2,m):
            for a in range(j+1):
                for i in range(k-1+a,m):
                    for b in range(1+j-a,m+1-i):
                        powers[k][j][i+b]+=powers[k-1][a][i]*powers[1][j-a][b]
        for i in range(j+2,m+1):
            powers[1][j+1][i]=sum((z[k]*powers[k][j][i] for k in range(2,m)),F(0))/(j+1)
    return sum(row[m] for row in powers[1])

def majorants(doc,m):
    rows=doc["disks"]
    radius=max(F(t["radius"]) for t in rows)
    def coeff(k,part):
        return min(F(t[part])*radius*(radius/F(t["radius"]))**(k-2) for t in rows)
    high=["higher_integral","short_event","transported_lift"]
    f=[0,1,upward(F(doc["quadratic"]["beta2"])*radius)]
    for k in range(3,m+1):
        f.append(upward(min(coeff(k,"beta"),sum(coeff(k,key) for key in high))))
    t=next(t for t in rows if F(t["radius"])==radius)
    tail=upward(radius*min(F(t["beta"]),sum(F(t[k]) for k in high)))
    a,b=map(F,[doc["spectral"]["angle_hi"],doc["spectral"]["angle_lo"]])
    q=doc["form"]
    omega=[1/b,F(q["form_derivative"])*radius]
    omega.extend(F(q["form_variation"])*(radius/F(q["form_radius"]))**k for k in range(2,m-1))
    energy=[0,0,1]
    z=[0,a]
    for k in range(2,m):
        z.append(upward(average_inverse((k+1)*a/2)*(f[k]+flow_known(z,k))))
        energy.append(upward(F(2,k+1)*sum(omega[j]*z[k-j] for j in range(k))))
    return radius,f,tail,energy

def barrier(doc,n,inflate):
    record=doc["results"][str(n)]
    m=record["degree"]
    require(3<=m<=12 and n==record["returns"],"inconsistent degree or count")
    R,f,tail,p=majorants(doc,m)
    witness={k:F(x) for k,x in record.items()}
    r=witness["outer"]
    require(r*F(doc["embed"])<=witness["free_outer"],"outer radius conversion")
    start=witness["free_start"]*F(doc["extract"])
    require(start==witness["start"] and 0<start<=r<R,"inner radius conversion")
    control=next(t for t in doc["disks"] if F(t["radius"])==witness["control_radius"])
    require(r<=F(control["radius"]) and F(control["event_contraction"])<1,"event inclusion")
    for key,cap in [("event","adjustment"),("lifted","lifted_outer"),("trajectory","trajectory_pad")]:
        require(r*F(control[key])<=witness[cap],"invalid "+cap)
    t=r/R
    g=polynomial(f,t)+tail*t**(m+1)/(1-t)
    end=min([R*g]+[r*(1+r*F(d["beta"])) for d in doc["disks"] if F(d["radius"])>=r])
    # Direct subtraction of the exact finite prefix, unlike the positive
    # spill recurrence used to produce the certificate.
    residual=polynomial(p,g)
    power=[F(1)]+[F(0)]*m
    for k in range(1,m+1):
        power=[sum(power[i-j]*f[j] for j in range(i+1)) for i in range(m+1)]
        residual-=p[k]*polynomial(power,t)
    require(residual>0,"invalid energy drift")
    threshold=r*r*(1-polynomial(p[3:],end/R)*end/R)
    require(threshold>0,"no energy barrier")
    if inflate:
        start*=F(101,100)
    e=start**2*(1+polynomial(p[3:],start/R)*start/R)/threshold
    test=e**(m-1)*(1+F((m-1)*n,2)*R**2*residual/threshold)**2
    require(test<1,f"{n} returns fail the strict barrier, ratio {float(test):.10g}")
    print(n,"returns, rational barrier ratio",format(float(test),".13g"))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--corrupt",action="store_true",help="Inflate the million-return input radius by one percent in memory.")
    args=parser.parse_args()
    doc=checked(HERE/"certificate.json",PIN)
    for path,pin in doc["sources"].items():
        require(sha256((HERE/path).read_bytes()).hexdigest()==pin,"changed generator "+path)
    cp=checked(HERE/"energy-checkpoint.json",doc["checkpoint"])
    for name,pin in cp["transport"].items():checked(HERE/(name+"-transport.json"),pin)
    checked(HERE/"rotations.json",cp["rotation_sha"])
    checked(HERE/"body-gains.json",cp["body_sha"])
    barrier(doc,1000,False)
    barrier(doc,1000000,args.corrupt)
