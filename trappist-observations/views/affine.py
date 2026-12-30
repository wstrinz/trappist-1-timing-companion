"""Resolve residual integer ambiguity by linear necessity or by signed construction.
Assumes the continuous coordinate certificate. No new observational times.
"""
from identify import *
from polytope import consistent
from oscillator import point
from bisect import bisect_left
Q=10**13
def rnd(x):return F(round(x*Q),Q)
def magnitude(I,a):return max(abs(u-a) for u in I)
def delay(g,r,width):
    # A visible in-front event near the reference time.  Convert the
    # relative radius to the absolute projection in the light equation.
    m=g['radial_speed']*width
    l,u=meet(g['rho'],(r[0]-m,r[1]+m))
    assert (l-F('5e-7'))**2-DISK**2>(l-F('.006'))**2
    eta=tuple(map(F,pair(a(LAM).sqrt(),10**19)))
    return meet(g['delay'],span(eta[0]*(l-F('.008')),eta[1]*(u+F('.003'))))
def enclose(test,q,limit=30000):
    # At this stage the time boxes are simultaneous necessary conditions.
    # A is a fixed phase in *unwrapped b* turns, not a free per-planet phase.
    assert len(q['labels'])==1 and all(len(k)==1 for k in q['differences'].values())
    A=mid(q['orientations'])
    J=magnitude(q['orientations'],A)
    T,D=q['time'],q['baseline']
    t0=mid(T)
    U=div(pt(test.duration),D)
    u0=rnd(mid(U))
    assert 10000<U[0]<U[1]<limit
    refs={};rows={}
    for k,O in test.o.items():
        p=k[0];g=test.g[p];f=test.f[p]
        r=q['differences'][k][0]
        section=plus(plus(T,by(test.beta[k],D)),test.Delta[k])
        possible=meet(test.trange,section)
        if not possible:
            return None,dict(reason='time',key=k)
        t=mid(possible)
        # A chord between two actual neighboring knots, containing t.
        # Angle roundoff at a knot is smaller than at an interpolated point.
        pos=8*t+f.j0
        i=min(pos//1,len(f.angle)-2)
        assert 0<=i<len(f.angle)-1 and i<=pos<=i+1
        secant=F(8*(f.angle[i+1]-f.angle[i]),L)
        error=16*(F('3e-8')/LO+F(2,L))+g['second']*(F(1,16)+magnitude(possible,t))
        rate=meet(g['rate'],(secant-error,secant+error))
        phase,uncertain,rho,local=point(f,t)
        width=magnitude(possible,t)
        loss=g['second']*width
        rate=meet(rate,(local[0]-loss,local[1]+loss))
        assert rate and rate[0]>0
        inv=(1/rate[1],1/rate[0])
        b=rnd(mid(inv))
        a1=A+r-phase
        lag=delay(g,rho,width)
        l=mid(lag)
        c=t-t0+b*a1-l
        # Seconds. Unknowns are epoch relative to the pivot, U-u0, U*(a-A).
        # Include rounding of the centers, using the same b in c and in the row.
        a2=rnd(c)
        z=u0*a2-(O-test.o[test.B])
        h=U[1]*(abs(c-a2)+magnitude(lag,l)+
                  (abs(a1)+J)*magnitude(inv,b)+(g['angle']+uncertain)*inv[1])
        e=ceil(h,10**8)
        cost=ceil(U[1]*(magnitude(lag,l)+(F('1.7e-7')+uncertain)/g['rate'][0]),10**8)
        lo,hi=test.tol[k]
        refs[k]=dict(shi=e,edge=cost,slope=b,dt=a2,c=z,tolerance=(lo,hi))
        rows[k+'+']=([1,a2,b],hi-z+e)
        rows[k+'-']=([-1,-a2,-b],-lo+z+e)
    object0=dict(epoch=t0,angle=A,unit=u0,scale=U,radius=J,coefficients=refs)
    sol,w=consistent(rows)
    if w is not None:
        return object0,dict(reason='plane',weights=w)
    return object0,None
def phase_time(f,y):
    i=bisect_left(f.angle,y*L)-1
    if not 0<=i<len(f.angle)-1:return None
    r=(y*L-f.angle[i])/(f.angle[i+1]-f.angle[i])
    t=(i-f.j0+r)/8
    assert f.value(t)==y
    return t
def verify(test,q,C,U,z):
    # No bounds or membership tests on the fitted clocks are taken
    # from the linear necessary conditions. Check an independent bracket
    # at an actual fixed edge-on sightline.
    assert U>0
    j=q['labels'][0];angle=z-j
    if not -F(1,2)<angle<F(1,2):return None
    alpha=F('1.7e-7')
    tt={};margin={};worst=F(0);impact=F(0);slopes=[];front=[]
    for k,O in test.o.items():
        f=test.f[k[0]];g=test.g[k[0]]
        n=q['differences'][k][0]+j
        y=n+angle
        t=phase_time(f,y)
        if t is None:return None
        for _ in range(2):
            phase,err,rho,rate=point(f,t)
            t=rnd(t+(y-phase)/mid(rate))
            if not f.low<t<f.high:return None
        phase,err,rho,rate=point(f,t)
        size=abs(phase-y)+err
        rad=ceil((size+alpha)/g['rate'][0],Q)
        lo=t-rad;hi=t+rad
        if not f.low<lo<hi<=f.high:return None
        assert g['rate'][0]*rad-size>=alpha
        # Strictly monotone longitude bounds the whole intervening sector.
        l,u=g['rho']
        cone=F('.001')
        assert (size+rad*g['rate'][1])*HI<cone
        speed=(g['K'][0]-u*cone*V)/u-F('2e-6')
        outer=u*cone+F('2e-6')
        near=l*LO*alpha*(1-cone*cone/6)-F('5e-7')
        # Opposite signs, strict derivative and positive front projection.
        assert near>0 and speed>0 and near*speed>F('1e-6')*F('1e-5')
        slope=(speed**2-outer*F('1.35'))/F('1.0004')**2
        face=l*(1-cone*cone/2)-F('5e-7')
        assert slope>0 and face>F('.86') and outer<F('.048')
        impact=max(impact,outer);slopes.append(slope);front.append(face)
        lag=delay(g,rho,rad)
        err=span(C+U*(lo-lag[1])-O,C+U*(hi-lag[0])-O)
        gap=min(err[0]-test.tol[k][0],test.tol[k][1]-err[1])
        if gap<=0:return None
        worst=max(worst,absolute(err))
        margin[k]=gap
        tt[k]=dict(n=n,emission=span(lo,hi),residual_s=err)
    assert len(margin)==len(test.o) and len(test.o)>0
    return dict(epoch_s=C,unit_s=U,az_turns=angle,b_index=j,margin=min(margin.values()),
        max_s=worst,slope=lower(min(slopes),G),front=lower(min(front),G),impact=ceil(impact,G),
        eps_turns=alpha,dates=tt)

def propose(test,q,info):
    # Attempt an interior witness. This step may be changed without affecting
    # the necessity test. All successful dates must pass verify().
    for reserve in (60,30,12,5,1,F('.25'),0):
        rows={}
        for k,r in info['coefficients'].items():
            a,b=r['dt'],r['slope']
            lo,hi=r['tolerance']
            h=min(F(reserve),F(hi-lo,5))+r['edge']
            rows[k+'+']=([1,a,b],hi-h-r['c'])
            rows[k+'-']=([-1,-a,-b],r['c']-lo-h)
        sol,_=consistent(rows)
        if sol is None:continue
        Z,dU,Y=sol
        U=rnd(info['unit']+dU)
        C=rnd(Z-U*info['epoch']+test.o[test.B])
        z=rnd(info['angle']+Y/U)
        verified=verify(test,q,C,U,z)
        if verified:return verified
    return None

def comparison(test,result):
    out=[]
    for q in result['remaining']:
        info,fail=enclose(test,q)
        rec=dict(index=q['labels'][0],original=q['original'])
        if fail is not None:
            rec.update(disposition='excluded',witness=fail)
            if fail['reason']=='plane':
                rec['rows']={k[:-1]:info['coefficients'][k[:-1]] for k in fail['weights']}
        else:
            cert=propose(test,q,info)
            if cert:rec.update(disposition='verified',solution=cert)
            else:rec.update(disposition='open')
        print(test.band,rec['index'],rec['disposition'],
            's',float(rec['solution']['max_s']) if 'solution' in rec else '',
            'obstruction',list(rec.get('rows',{})),flush=True)
        out.append(rec)
    return out

def certify(name):
    cfg,curves=build(name)
    parent=BASE/'results'/('identify-'+name+'.json')
    old=json.loads(parent.read_bytes())
    assert json.loads(json.dumps(cfg,default=str))==old['phase']
    out={}
    for which in tests_for(name):
        test=Test(cfg['geometry'],curves,which)
        assert len(test.o)==159
        result=test.run()
        assert json.loads(json.dumps(result,default=str))==old['tests'][which]
        out[which]=comparison(test,result)
    return dict(name=name,source=sha256(parent.read_bytes()).hexdigest(),cases=out)
if __name__=='__main__':
    name=sys.argv[1]
    path=BASE/'results'/('aliases-'+name+'.json')
    if '--record' in sys.argv:assert not path.exists()
    save_or_check(path,certify(name),'--record' in sys.argv)

