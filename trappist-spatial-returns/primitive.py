"""Carry the analytic higher-order remainder after the rotation identity."""
from fractions import Fraction as F
from bounds import up, supersolution, form_bounds
from spatial import ctx,a,nominal
from transport import rounded
import complex_field
import field
import quadratic

def prepare(d):
    records=[]
    q=quadratic.compare(d,records)
    pad=F("1e-4")
    h=complex_field.certify(pad,F("1e-5"))
    real=field.certify(pad)
    # The first three coefficients are controlled at the real center.
    # For the rest use the field on a 0.07 complex disk.
    b=F("0.07")
    h["third_tail"]=up(field.sqrt_hi(F(8))*real["third"]/6+
                       h["disk_size"]*pad/b**4/(1-pad/b))
    h["center_second"]=real["second"]+real["pn2"]
    dt=nominal()[1].upper()/144
    L=a(d["field"]["log"])
    for j,row in enumerate(records):
        width=1 if j in (0,72) else 2
        row["duration"]=F(rounded(width*dt))
        for k in (1,2,3,4):
            row[k]=F(rounded(width*((k*dt*L).exp()-1)/(k*L)))
    return records,h,q

def moment(row,k=0):
    return row[k] if k else row["duration"]

def extras(row,h,r,c,shift):
    # |delta - z ell|/|z|² <= B + e^Lt c, at distance t from knot.
    b=row["primitive"]
    u=row["linear"]
    m=[moment(row,shift+i) for i in range(4)]
    one=b*m[0]+c*m[1]
    two=b*b*m[0]+2*b*c*m[1]+c*c*m[2]
    v=u+r*b
    w=r*c
    three=v**3*m[0]+3*v**2*w*m[1]+3*v*w*w*m[2]+w**3*m[3]
    return up(row["mixed"]*r*one+h["center_second"]*r*r*two/2+h["third_tail"]*r*three)

def disk(d,prepared,r):
    rows,h,q=prepared
    J=d["level"]
    s=d["embed"]
    v=supersolution(s,r*J*h["levels2"]/2)
    lift=up(J*h["levels2"]*v*v/2)
    rho=F("1e-5")
    assert v*r<rho and s+r*lift<v and rho*J*h["levels2"]<1
    E=d["growth"]
    initial=lift+rows[0]["primitive"]
    source=[]
    tube=F(0)
    projected=q["jumps"]+initial*d["suffix"][0]+d["extract"]*rows[-1]["primitive"]
    higher=F(0)
    for i,row in enumerate(rows):
        gains=d["segments"][i]
        prev=up(gains[0]*initial+sum(y*x for y,x in zip(gains[:-1],source,strict=True)))
        base=up(E*row["face"]+row["raw"]*row[1])
        c=prev+base
        for _ in range(40):
            src=base+extras(row,h,r,c,1)
            if c>prev+src:break
            c=up((prev+src)*F("1.00000001"))+F("1e-14")
            if c*r*r>h["pad"]:raise ValueError("rotation comparison left tube")
        else:raise ValueError("rotation comparison failed")
        source.append(src)
        tube=max(tube,row["linear"]+r*(row["primitive"]+E*c))
        increment=row["dual"]*extras(row,h,r,c,0)
        higher+=increment
        projected+=row["projected"]*row["duration"]+increment
    if tube*r>=h["pad"]:raise ValueError("field pad")
    terminal=up(rows[-1]["primitive"]+c)
    before=up(d["prefix"][-1]+r*terminal)
    H=h["event2_blocks"]
    def short(w):
        return H[0][0]*before**2/2+field.norm2(H[0][1:])*before*w+h["event2"]*w*w/2
    w=d["event_linear"]+r*d["event"]*terminal
    for _ in range(30):
        w=up(d["event_linear"]+r*d["event"]*(terminal+short(w)))+F(1,10**15)
        if w>d["event_linear"]+r*d["event"]*(terminal+short(w)):break
    else:raise ValueError("signed event")
    ratio=d["event"]*h["event2"]*r*field.norm2((before,w))
    endpoint=up(before+r*short(w))
    if max(before,w)*r>=h["event_domain"] or ratio>=1 or endpoint*r>=rho:
        raise ValueError("event re-entry")
    # The primitive, jumps, and the commutator on the linear solution
    # contribute only at degree two. For k>=3 only the integral excess,
    # the transported lift correction and the short-event remainder enter.
    return dict(radius=r,beta=up(projected+d["extract"]*short(w)),
                higher_integral=up(higher),transported_lift=up(lift*d["suffix"][0]),
                short_event=up(d["extract"]*short(w)),lifted=v,
                trajectory=up(tube),terminal=before,terminal_error=terminal,event=w,
                event_contraction=up(ratio),endpoint=endpoint)

if __name__=="__main__":
    from bounds import transport_inputs
    d=transport_inputs()
    prepared=prepare(d)
    for radius in ("1e-10","1e-7","5e-7","1e-6","2e-6","5e-6","1e-5"):
        try:result=disk(d,prepared,F(radius))
        except ValueError as exc:
            print(radius,exc);break
        print({k:float(x) for k,x in result.items()})
