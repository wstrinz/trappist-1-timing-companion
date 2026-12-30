"""Uniform real quadratic coefficient and analytic excess after removing Kepler rotations."""
from fractions import Fraction as F
from flint import arb_mat as M, arb as A, ctx
import range_section as section
import range_frames as frames
import range_field as field
from range_frames import a,cap,sharp,SCALE
from range_body import primary_data,size,I
from range_energy import up,lift,energy,propose

def mat(n,m,f):
    return M([[f(i,j) for j in range(m)] for i in range(n)])
def transpose(B):return B.transpose()

def level_curvature(raw,d,fr):
    """Hessian of the level map and derivative of its pullback on the moving chart."""
    x,_,_=section.entrance(-1,1)
    components=[]
    for planar in (True,False):
        key="planar" if planar else "normal"
        P,G,L,N,O=section.horizontal(-1,1,planar)
        S,_=frames.proposal(planar,None,None,None,False)
        # Include the full moving frame and the metric defect for this block.
        U=P*frames.hull(S)/(1-a(fr[key]['metric_defect'])).sqrt()
        dim=2 if planar else 1
        n=7*dim
        def jac(i,j):
            if i<n:return int(j==i+n)
            if j>=n or (i-n)//dim!=j//dim:return 0
            k=j//dim
            q=x[2*k:2*k+2] if planar else [A(0)]
            r2=sum(y*y for y in x[2*k:2*k+2])
            return (3*q[i%dim]*q[j%dim]/r2-int(i-n==j))/(r2*r2.sqrt())
        primary=mat(2*n,2*n,jac)
        components.append((U,O,L,sharp(transpose(U)*O*primary*U),sharp(transpose(U)*O*L)))
    # Energy Hessian from the primary field plus the perturbing Jacobian.
    m=list(map(a,raw["masses"]))
    sep=[list(map(a,row)) for row in raw["pair"]]
    r=list(map(a,raw["star"]))
    def coupling(i,j):
        result=2*m[j]/r[j]**3
        if i!=j:return result+2*m[j]/sep[i][j]**3
        return result+sum(2*m[l]/sep[i][l]**3 for l in I if l!=i)
    error=sharp(mat(7,7,coupling))+a(raw["pn1"])
    h=max(c[3] for c in components)+max(v.upper() for v in m)*error*a(d["embed"])**2
    U,O,*_=components[0]
    rot=mat(28,28,lambda i,j:(1 if i%2==0 else -1)*int(j==(i^1)))
    axial=sharp(transpose(U)*O*rot*U)
    # Transverse Hessian has zero diagonal blocks. Bilinear estimate from
    # 2 |z_p| |z_v| <= |z|^2, with the combined input norm at most one.
    transverse=max(v.upper() for v in m)*sharp(U)*sharp(components[1][0])
    level=size([h,axial,transverse])
    slope=2*SCALE*max(c[4] for c in components)*level
    return level,slope

def compare(d,fr,records):
    ctx.prec=160
    raw=d['field']
    level,slope=level_curvature(raw,d,fr)
    motions={k:fr[k]['rotations'] for k in fr}
    m,r,R,sep,length,extra,H,tail=primary_data(raw)
    step=a('1.05')
    logs=[(1+2/x**3)/2 for x in r]
    E=[(step*L).exp().upper() for L in logs]
    J=[((v-1)/L).upper() for v,L in zip(E,logs)]
    HT=list(map(list,zip(*H)))
    def envelope(c,rem,coupling):
        v=rem
        for _ in range(20):
            force=[c[i]*extra[i]+sum(coupling[i][j]*(length[j]*c[j]+v[j]) for j in I) for i in I]
            trial=[(E[i]*rem[i]+J[i]*force[i]).upper() for i in I]
            if all(trial[i]<v[i] for i in I):return v
            v=[(x*a("1.000001")+a("1e-20")).upper() for x in trial]
        raise ValueError("rotation residual inclusion")
    boundary,bulk,jumps=A(0),A(0),A(0)
    previous=None
    for j in range(73):
        p=[list(map(a,row)) for row in motions["planar"][j]]
        n=[list(map(a,row)) for row in motions["normal"][j]]
        alpha,gamma=[t[0] for t in p],[t[2] for t in p]
        du,dv=([max(b[k].upper(),e[k].upper()) for b,e in zip(p,n)] for k in (1,3))
        u=envelope(alpha,du,H)
        v=envelope(gamma,dv,HT)
        X=[length[i]*alpha[i]+u[i] for i in I]
        Y=[length[i]*gamma[i]+v[i] for i in I]
        pos=[R[i]*alpha[i]+u[i] for i in I]
        vel=[R[i]*gamma[i]+v[i] for i in I]
        if j==0 or j==72:
            boundary+=sum((gamma[i]*length[i]+dv[i])*
                          (alpha[i]**2*length[i]/2+alpha[i]*du[i]) for i in I)
        face=A(0)
        if previous is not None:
            # The jump of the rotation primitive at a shared half-panel
            # face is (a-b) J ((ell-aJx)+(ell-bJx))/2.
            jumps+=sum(Y[i]*(previous[i]+u[i])**2/(2*r[i]) for i in I)
            face=size([(previous[i]+u[i])**2/(2*r[i]) for i in I])
        previous=u
        integral=A(0)
        residual=[]
        mixed=[]
        for i in I:
            central=3*u[i]**2/r[i]**4
            mutual=sum(3*m[k]*(pos[i]+pos[k])**2/sep[i][k]**4 for k in I if i!=k)
            recoil=sum(3*m[k]*pos[k]**2/r[k]**4 for k in I)
            commutator=alpha[i]**2*extra[i]/2+sum(H[i][k]*(
                (alpha[i]+alpha[k])*X[k]+alpha[k]**2*length[k]/2) for k in I)
            integral+=vel[i]*(central+mutual+recoil)+Y[i]*commutator
            residual.append(central+mutual+recoil+commutator)
            # One argument follows the actual linear solution, the other
            # has arbitrary unit Euclidean norm.
            mixed.append(6*(pos[i]/r[i]**4+sum(m[k]*pos[k]/r[k]**4 for k in I)
                +sum(m[k]*A(2).sqrt()*(pos[i]+pos[k])/sep[i][k]**4 for k in I if k!=i)))
        integral+=size(Y)*a(raw["pn2"])*size(X)**2/2
        bulk+=integral*step*(1 if j in (0,72) else 2)
        if records is not None:
            row=dict(face=face,primitive=size([alpha[i]**2*length[i]/2+alpha[i]*u[i] for i in I]),
                     linear=size(X),dual=size(Y),mixed=size(mixed)+2*a(raw["pn2"])*size(X),
                     raw=size(residual)+a(raw["pn2"])*size(X)**2/2,projected=integral)
            records.append({k:cap(v) for k,v in row.items()})
    initial=a(d["suffix"][0])*a(d["level"])*level/2
    z=a(d["prefix"][-1])
    w=a(d["event_linear"])
    # At zero signed correction the pure endpoint Hessian is zero.
    event=a(d["extract"])*((a(raw["first"])**2+1).sqrt()*z*w+a(raw["event2"])*w*w/2)
    return {k:cap(v) for k,v in dict(bulk=bulk,jumps=jumps,boundary=boundary,
        initial=initial,event=event,level2=level,form_derivative=slope,
        beta2=bulk+jumps+boundary+initial+event).items()}


def prepare(d,fr):
    records=[]
    q=compare(d,fr,records)
    h=d['field'].copy()
    pad=h['pad']
    # The Newtonian excess bound is linear in the displacement.
    change=2*h['excess']-h['pn2']
    assert change>0
    rho=F('.05')
    lam=F(section.inputs(section.audit_module())[0]['lambda_reference'])
    pn=field.pn_caps(h['masses'],lam,h['star'],h['pair'],h['speed'],rho)[0]
    assert pad<rho
    h['third_tail']=up(change/(6*pad)+pn/(rho**3*(1-pad/rho)))
    h['center_second']=h['second']
    dt=a('1.05')
    L=a(h['log'])
    for j,row in enumerate(records):
        width=1 if j in (0,72) else 2
        row['duration']=cap(width*dt)
        for k in (1,2,3,4):
            row[k]=cap(width*((k*dt*L).exp()-1)/(k*L))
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
    v,lift0=lift(d,h,r)
    rho=h['pad']
    E=d["growth"]
    initial=lift0+rows[0]["primitive"]
    source=[]
    C=[]
    pointwise=[]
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
        C.append(c)
        pointwise.append(up(row['linear']+r*(row['primitive']+E*c)))
        tube=max(tube,row["linear"]+r*(row["primitive"]+E*c))
        increment=row["dual"]*extras(row,h,r,c,0)
        higher+=increment
        projected+=row["projected"]*row["duration"]+increment
    if tube*r>=h["pad"]:raise ValueError("field pad")
    terminal=up(rows[-1]["primitive"]+c)
    before=up(d["prefix"][-1]+r*terminal)
    H=h["event2_blocks"]
    def short(w):
        return H[0][0]*before**2/2+field.norm(H[0][1:])*before*w+h["event2"]*w*w/2
    w=d["event_linear"]+r*d["event"]*terminal
    for _ in range(30):
        w=up(d["event_linear"]+r*d["event"]*(terminal+short(w)))+F(1,10**15)
        if w>d["event_linear"]+r*d["event"]*(terminal+short(w)):break
    else:raise ValueError("signed event")
    ratio=d["event"]*h["event2"]*r*field.norm((before,w))
    endpoint=up(before+r*short(w))
    if field.norm((before,w))*r>=h["event_domain"] or ratio>=1 or endpoint*r>=rho:
        raise ValueError("event re-entry")
    # The primitive, jumps, and the commutator on the linear solution
    # contribute only at degree two. For k>=3 only the integral excess,
    # the transported lift correction and the short-event remainder enter.
    return dict(correction=C,pointwise=pointwise,radius=r,beta=up(projected+d["extract"]*short(w)),
                higher_integral=up(higher),transported_lift=up(lift0*d["suffix"][0]),
                short_event=up(d["extract"]*short(w)),lift=v,
                tube=up(tube),linear_plus_error=before,terminal_error=terminal,event=w,
                event_contraction=up(ratio),endpoint=endpoint)


def improved(g,d,fr,body_rows):
    combined={**g,**d}
    prepared=prepare(combined,fr)
    q=prepared[2]
    rows=[]
    last=None
    for r in (F(t,10**k) for k in range(11,5,-1) for t in (1,2,4,6,8)):
        try:
            if r*g['embed']>=d['field']['pad']:break
            rows.append(disk(combined,prepared,r))
        except ValueError as e:
            if not rows:raise
            last=dict(radius=r,obstruction=str(e))
            break
    groups=[[(p['radius'],p[key]) for p in rows]
            for key in ('transported_lift','higher_integral','short_event')]
    assert all(x['radius']<=rows[-1]['radius'] for x in body_rows)
    allrows=sorted(body_rows+rows,key=lambda t:t['radius'])
    f,en=energy(g,d['field'],allrows,dict(quadratic=q['beta2'],higher_parts=groups,form_derivative=q['form_derivative']))
    records=[{str(k):v for k,v in row.items()} for row in prepared[0]]
    return dict(quadratic=q,third_tail=prepared[1]['third_tail'],rows=rows,limit=last,
                integrals=records),en

if __name__=='__main__':
    import json,range_body,range_energy as core
    fr=json.loads((frames.HERE/'frames.json').read_bytes())
    g,h,d,motion=core.prepare(fr,frames.ANGLE)
    body=range_body.comparison(d,motion)
    rows,_=core.disks(g,h,d,core.unpack(body),'body')
    data,en=improved(g,d,fr,rows)
    print({k:float(v) for k,v in data['quadratic'].items()})
    print(len(data['rows']),float(en.radius),data['limit'])
    propose(g,en,1000000)

