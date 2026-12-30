"""Check the finite-window spatial IVP inequalities and event dates from the signed logs."""
from initial import *
from math import isqrt
from roots import catalog
import argparse
DEN=10**70
def sqrt_down(x):
    return F(isqrt((x*DEN*DEN)//1),DEN)
def sqrt_up(x):return sqrt_down(x)+F(1,DEN)
def floor4(x):
    k=1
    while x*k<1000 and k<DEN:k*=10
    return F((x*k)//1,k)
def up17(x):
    assert x>=0
    return x*(1+F('1e-14'))+F('1e-240')
def down17(x):
    assert x>0
    return x*(1-F('1e-14'))

def transfer(row,override=None,step=F(1,8)):
    count,high,se,sd,ma,mb,l,u,p,v,k,y,margin,depth,splits=row
    assert count.denominator==1 and 0<count<=1000000
    assert down17(l)>F('.875') and up17(u)<F('5.79') and down17(p)>F('.225')
    assert up17(v)<F('1.24') and down17(k)>F('.63')
    assert down17(y)>F('4e-10') and margin>0 and depth<=35
    assert 0<ma**2<=up17(se) and 0<mb**2<=up17(sd) and high>=28*65536
    gain=sqrt_up(up17(high))
    forward=abs(step)
    assert forward in (F(1,8),F(1,16),F(1,32),F(1,4))
    if forward==F(1,4):
        # Stream S4 charges the 2.2 propagation factors in se and sd.
        zbound,nonlinear=F('2.23'),18
        assert a(F('3.12')*forward).exp()<a('2.2')
        assert F('2.2')*F('1.01')<zbound
        assert F('2.2')*13*forward*zbound**2/2<nonlinear
    else:zbound,nonlinear=F('1.52'),3
    A0=sqrt_up(up17(se));B0=sqrt_up(up17(sd));C0=nonlinear*sqrt_up(count)
    b=gain*B0;c=gain*C0;d=gain*A0
    # Choose a sufficient radius at all intermediate nodes, using the
    # maximum of the concave scalar margin. No unverified floating maximum.
    if b>=1:raise ValueError(('linear variation error',float(b)))
    r=floor4(min(F('8e-11') if forward==F(1,4) else F('1e-10'),(1-b)/(2*c)))
    q=d+b*r+c*r**2
    if q>=r:raise ValueError(('Green closure',float(r),float(q),float(q/r)))
    # Each trajectory contributes through the initial column with weight 256.
    init=floor4(min(F('1e-10'),256*sqrt_down(r*r-q*q)/gain))
    if override is not None:init=override
    assert 0<init<=r<=F('1e-10')
    condition=(gain*init/256)**2+q*q
    if condition>=r*r:raise ValueError('Initial ball too large for signed transfer')
    # Local first-exit envelope comparing each true x to the same polynomial.
    assert zbound*r+up17(ma)+up17(mb)*r+nonlinear*r*r<F('2e-10')
    return dict(steps=int(count),gain=up(gain),constant=up(d,10**40),linear=up(b),
        quadratic=up(c),nodes=r,initial=init,check=up(condition/r**2),
        minimum_separation=down(down17(p)),inner_star=down(down17(l)),outside=up(up17(u)),
        initial_shape=down(down17(margin),10**22),subdivisions=int(splits),max_depth=int(depth))

def read_stream(path):
    rows=path.read_text().splitlines()
    head=rows.pop(0).split();tail=rows.pop().split()
    assert len(head)==5 and head[0] in ('S2','S4') and tail[0]=='Z'
    N=int(head[-1]);h=F(head[3])
    assert 0<N*abs(h)<=15000
    if head[0]=='S2':assert abs(h) in (F(1,8),F(1,16),F(1,32))
    else:assert abs(h)==F(1,4)
    assert 5<=int(head[2])<int(head[1])<=40
    cv=[0]*7;markers=[];events=[];last=-1
    for line in rows:
        d=line.split()
        if d[0]=='R':
            i,num,step=map(int,d[1:4]);tau,x,v,*aux=map(F,d[4:])
            assert len(aux)==12 and max(map(abs,aux))<6
            aux[2*i:2*i]=[x,v]
            def reflex(z):
                return -sum(m*t for m,t in zip(MASSES,z,strict=True))/(1+sum(MASSES))
            sx,sv=reflex(aux[::2]),reflex(aux[1::2])
            assert abs(sx)<F('.002') and abs(sv)<F('.00028')
            assert 0<=i<7 and num==cv[i] and last<=step<N and 0<tau<1
            assert F('.87')<x<F('5.8') and F('.2')<v<F('1.25')
            cv[i]+=1;last=step
            events.append((i,num,step,tau,x,v,sx,sv))
        else:
            assert d[0]=='G' and len(d)==16
            record=list(map(F,d[1:]))
            if markers:
                for j in (1,2,3,4,5,7,9,13,14):assert record[j]>=markers[-1][j]
                for j in (6,8,10,11,12):assert record[j]<=markers[-1][j]
            markers.append(record)
    assert list(map(int,tail[1:]))==cv
    assert [r[0] for r in markers]==sorted(set([1,N]+list(range(1000,N+1,1000))))
    return h,markers[-1],events

def one_root(h,step,tau,x,v,sx,sv,star,origin,unit):
    # The numerical near-zero is certified on a central time polynomial by Arb.
    # The reparse, knot and within-step errors are charged here for the whole ball.
    clock=F('1e-13')
    t=h*(step+tau)
    assert clock>abs(h)*F('1e-14')
    actual=F('2e-10')
    coord=actual+F('1e-11')+clock*5
    assert coord<F('3e-10')
    # |proxy_y| may change by at most 5 times the clock separation.
    vmin=v-F('.0002')
    assert F('.0002')>5*(F('.00002')+clock)+actual+F('1e-11')+F('5e-6')+star['derivative_error']
    # At t the signed y displacement of the star is approximately
    # eta*x*sv. Delay uncertainty, curvature and the ADM proxy difference
    # are bounded at t. Move the center by the signed time correction.
    eta=a(LAM).sqrt()
    light=eta*a(x*sv)
    move=-down(light/a(v),10**16)
    lagerr=F('.000278')*(coord+star['displacement'])
    excess=(star['star_leg']**2*star['accel']/2
            +lagerr*abs(sv)+star['star_leg']*(star['proxy_error']+sum(MASSES)*coord))
    center=coord+excess+up(abs(light+a(v*move)))+abs(move)*F('.0002')
    width=up((center+star['xlim'])/vmin+F('1e-12'))
    assert width*vmin>center+star['xlim']
    assert abs(move)+width<F('.00002')
    possible=coord+F('1.26')*(abs(move)+width)
    assert possible<F('.001')
    front=x-possible-star['displacement']
    assert front>F('.86')
    rise=(vmin**2-F('1.35')*star['impact'])/(2-star['arrival_lower'])**2
    assert rise>F('.039')
    ex=sum(MASSES)*coord+star['bary_drift']*abs(t)+star['speed']*(abs(move)+width)
    arr=a(t+move)+ball(width)-eta*(a(x+sx)+ball(possible+ex))
    bjd=a(origin)+a(unit)*arr
    return bjd,dict(t=t+move,correction=move,half_model=width,min_front=down(front),
        min_arrival_slope=down(rise),sign_slack=down(width*vmin-center-star['xlim'],10**18),
        date=pair(bjd,10**12))

def chronology(path,x,origin,unit,override=None):
    h,g,events=read_stream(path)
    report=transfer(g,override,h)
    first=winding(x);star=observer()
    report.update(h=h,sha256=sha256(path.read_bytes()).hexdigest(),events=len(events))
    times={};extrema=[]
    prior={}
    for i,num,k,tau,q,v,sx,sv in events:
        n=first[i]+num if h>0 else first[i]-1-num
        key=P[i]+str(n)
        assert key not in times
        t=h*(k+tau)
        if abs(t)>abs(h)*report['steps']-F('.003'):
            # Allow for the star emission instant at the external end.
            continue
        assert abs(t)>F('.003')
        if i in prior:assert abs(t)-prior[i]>4
        prior[i]=abs(t)
        b,r=one_root(h,k,tau,q,v,sx,sv,star,origin,unit)
        assert r['sign_slack']>0
        times[key]=(b,r)
        extrema.append((r['min_front'],r['min_arrival_slope'],up(b.rad()*86400,10**8)))
    report.update(brackets=len(extrema),front=min(x[0] for x in extrema),slope=min(x[1] for x in extrema),
                  max_radius_seconds=max(x[2] for x in extrema))
    print(path.name,'events',len(times),'green',*[float(report[k]) for k in ('gain','constant','linear','quadratic')],
          'start',float(report['initial']),'knot',float(report['nodes']),'check',float(report['check']),
          'worst halfwidth seconds',float(report['max_radius_seconds']),flush=True)
    return report,times

def certify(name,pilot=False):
    x,origin,unit=input42(False,name)
    caps(x)
    if pilot:
        q,times=chronology(HERE/'ray-1280.txt',x,origin,unit)
        return q
    times={};cert={}
    for d in ('back','forward'):
        report,t=chronology(HERE/(name+'-v2-'+d+'.txt'),x,origin,unit)
        assert report['h']*report['steps']==(-2400 if d=='back' else 13600)
        cert[d]=report
        assert not set(t)&set(times)
        times.update(t)
    start=min(report['initial'] for report in cert.values())
    groups=catalog()
    samples={};scores={}
    for group,rows in groups.items():
        err=[]
        for p,n,v,*_ in rows:
            key=p+str(n)
            assert key in times
            y,r=times[key]
            if v is not None:
                residual=(y-a(v))*86400
                r['error_s']=pair(residual,10**6)
                err.append(residual)
            samples[key]=dict(**r,group=group)
        if err:
            lo=sum(t.abs_lower()**2 for t in err)/len(err)
            hi=sum(t.abs_upper()**2 for t in err)/len(err)
            scores[group]=[down(lo.sqrt(),10**6),up(hi.sqrt(),10**6)]
    gap=(times['h140'][0]-times['b1964'][0])*86400
    print(name,'signed gap',gap,'RMS seconds',scores)
    assert len(samples)==225
    return dict(chronology=cert,initial=start,continuous=F('2e-10'),rms_s=scores,
                gap_s=pair(gap,10**6),samples=samples,observer=observer())
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('name',choices=[*SUBJECT,'pilot'])
    ap.add_argument('--record',action='store_true')
    a1=ap.parse_args()
    if a1.name=='pilot':certify('ray',True)
    else:save_or_check(BASE/'results'/(a1.name+'-ivp.json'),certify(a1.name),a1.record)
