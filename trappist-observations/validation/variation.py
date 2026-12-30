"""Bound the true flow Jacobian and the timing derivative over an entire IVP ball.

No tangent of a fitted ephemeris or historical data enter the proof. The
native local polynomial and its certified tangent defect are used on each
step, with the existing Green majorant for the nonautonomous product.
"""
from bands import *
import tilted
LIMIT=10**10
JGRID=1<<144
W=100*D
def updiv(a,b):return -(-a//b)

def stretch(blocks,h,radius):
    if abs(h)==F(1,4):
        L,Z,C,T=F('2.2'),223,18,16
    else:
        L,Z,C,T=F('1.5'),152,3,4
    assert L*abs(h)*13*Z/100<T
    U=ceilint((radius*D/256)**2)
    J=JGRID//65536
    assert J*65536==JGRID
    log=[];k=0;previous=0
    for n,g,a0,b0 in blocks:
        assert g>=previous
        previous=g
        for _ in range(n):
            v=isqrt(g*U//K)+1
            r=a0+updiv(v*(b0+C*v),D)
            delta=Z*v+100*r
            assert v*LIMIT<=D and delta*LIMIT<2*W
            # delta/W bounds the actual displacement from P during the
            # step. l/W bounds the terminal Jacobian error against A.
            l=100*b0+T*delta
            J+=updiv(J*g*l*l,K*W*W)
            U+=r*r
        k+=n
        log.append([k,g,J,U])
    v=isqrt(g*U//K)+1
    assert v*LIMIT<=D
    knot=sqrt_up(F(g*J,K*JGRID))
    assert knot>1
    return dict(steps=k,knots=ceilint(knot),continuous=ceilint(L*knot),
                stack=F(J,JGRID),records=log)

def optical(field):
    # Operator norms with respect to the simultaneous relative raw state.
    # p bounds D of the relative PN correction. j bounds D of V_star-w0.
    mu=sum(MASSES);l=F('.87')
    w0=mu*F('1.25');w=F('1.26')
    assert w0+F('1.25')<w
    p=field['PN'][1]
    j=LAM*(F(3,2)*w0**2*mu+mu/(4*l)*((12*w0+16*w)/l+12*mu+16*(1+mu)+4*w/l))
    v0=mu+j
    s=mu+15000*(j+mu*p)
    assert s<F('.0004') and v0<F('.0003')
    # Each derivative is now relative to M, the maximum raw flow
    # Jacobian, at a single fixed reduced arrival time.
    eta=F('.000278');lp=F('.9996')
    assert a(LAM).sqrt()<a(eta)
    assert lp<1-eta*(F('1.26')+observer()['speed']) and lp<observer()['arrival_lower']
    dx=(1+2*s)/lp
    dv=(1+p+2*v0+F('1.35')*eta*dx)/lp**2
    apparent_speed=(F('1.26')+2*observer()['speed'])/lp
    g=dx*apparent_speed+tilted.R*dv
    assert dx<F('1.01') and dv<F('1.01') and g<F('1.32')
    return {k:up(u,10**15) for k,u in dict(pn=p,star_pn=j,star_v=v0,star_x=s,
                                  sky_position=dx,sky_slope=dv,speed=apparent_speed,event=g).items()}

def raw_info(name):
    def read(n):return json.loads((BASE/'results'/(n+'.json')).read_bytes())
    if name=='pilot':
        x,epoch,unit=input42()
        info=read('bands-pilot')
        times=read('quarters')
        obs={'edge':F(times['s2']['slope'])}
        files={'pilot':(HERE/'ray-1280.txt',info['arcs']['pilot']['digest'])}
        return x,unit,F(info['initial']),files,obs
    if name in ('profile','widths','joint'):
        z=read('witness' if name=='profile' else name)
        p=BASE/name/'state.txt'
        x=list(map(F,p.read_text().split()))
        assert len(x)==42 and sha256(p.read_bytes()).hexdigest()==read('profile' if name=='profile' else name+'-input')['input_sha256']
        obs={k:F(z[k]['min_slope']) for k in ('edge','tilt')}
        if name=='profile':obs['interior']=F(read('interior')['full']['min_slope'])
        files={s:(BASE/name/(s+'.txt'),d['ledger']['sha256']) for s,d in z['arcs'].items()}
        return x,F(z['time_unit_s'])/86400,F(z['initial']),files,obs
    x,epoch,unit=input42(False,name)
    z=read('bands-'+name)
    files={s:(HERE/(name+'-v2-'+s+'.txt'),d['digest']) for s,d in z['arcs'].items()}
    obs={}
    for mode,kind in [('edge','ivp'),('tilt','tilted')]:
        vals=read(name+'-'+kind)['samples']
        assert len(vals)==225
        obs[mode]=min(F(r['min_arrival_slope']) for r in vals.values())
    return x,unit,F(z['initial']),files,obs

def check(name):
    x,unit,ri,files,slopes=raw_info(name)
    star=optical(caps(x))
    assert unit>0 and F(0)<ri<F('1e-10') and min(slopes.values())>F('.02')
    blocks={}
    for side,(path,digest) in files.items():
        assert sha256(path.read_bytes()).hexdigest()==digest
        h,simple,chunk=prepare(path)
        assert h*simple['steps']=={'pilot':160,'forward':10000 if name in ('profile','widths','joint') else 13600,'back':-2400}[side]
        blocks[side]=h,chunk
    cases={}
    for factor in (1,2,10):
        radius=ri/factor
        results={k:stretch(b,h,radius) for k,(h,b) in blocks.items()}
        M=max(d['continuous'] for d in results.values())
        # For fixed direction, scale and epoch, for every pair of initial
        # states in the same ball. Bound(s) at the certified events.
        timing={}
        for k,s in slopes.items():
            lip=star['event']*M*unit*86400/s
            if k=='interior':lip*=1+F('2e-8')
            timing[k]=dict(min_slope=s,seconds_per_unit=ceilint(lip),
                           seconds_from_center=up(lip*radius,10**12))
        cases[str(factor)]=dict(raw=radius,arcs=results,flow_jacobian=M,
                                 radius_times_bound=up(radius*M,10**20),event=timing)
        print(name,factor,'radius',float(radius),'M',M,'time displacement s',
              {k:float(v['seconds_from_center']) for k,v in timing.items()},flush=True)
    return dict(trajectory=name,optical=star,tick=86400*unit,certified=cases)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use normal Python')
    name=sys.argv[1];assert name in ('pilot','profile','widths','joint',*SUBJECT)
    save_or_check(BASE/'results'/('variation-'+name+'.json'),check(name),'--record' in sys.argv)
