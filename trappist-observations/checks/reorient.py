"""Can any inertial direction or positive affine clock repair the h discrepancies?

The revolution of each event is followed from the frozen observer through
the common principal azimuth. This test makes no choice of alternate labels.
All comparisons use outward arithmetic on the authenticated finite IVP.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'validation'))
import verify as ve
from initial import *
from exclude import lower,ceil
from comparison import data
ZERO=F(0)
DAY=86400
V=F('1.26')
R=F('.060')
PAD=F('1e-8')
ACC=F('.006')
KERR=F('.00004')
E0=F('.070001')  # visible sector error including meridian proposal
MAXB=F('4.4')
SEP=F('6.4')
RATE=F('1.45')
ETA=(F('.000277'),F('.000278'))
GRID=10**12
def span(l,h):
    assert l<=h
    return lower(l,GRID),ceil(h,GRID)
def plus(x,y):return span(x[0]+y[0],x[1]+y[1])
def diff(x,y):return span(x[0]-y[1],x[1]-y[0])
def box(r):return (-r,r)
def pt(z):return z,z
def product(x,y):
    v=[q*p for q in x for p in y]
    return span(min(v),max(v))
def inv(x):
    assert x[0]>0
    return span(1/x[1],1/x[0])
def div(x,y):return product(x,inv(y))
def absolute(x):return max(map(abs,x))

def global_caps(x):
    field=caps(x);obs=observer()
    mu=sum(MASSES)
    eps=mu/F('.87')**2+mu/F('.22')**2+field['PN'][0]+5*field['PN'][1]
    assert eps<ACC
    assert obs['position']<F('.002') and obs['displacement']<F('5e-7')
    assert obs['derivative_error']<F('2e-6')
    assert a(LAM).sqrt()>a(ETA[0]) and a(LAM).sqrt()<a(ETA[1])
    assert (F('.87')**2-PAD**2)>F('.8699')**2 and V/F('.8699')<RATE
    assert (F('.070')-F('.070')**3/6)*F('.8699')>R+F('1e-6')
    assert a('3.14159')<A.pi()<a('3.14160')
    assert SEP-(F('3.14159')-E0-PAD)/RATE<MAXB
    assert F('.629')-F('5.8')*F('5e-6')>F('.6289')
    assert F('5.8')*F('5e-6')+3*PAD*8<KERR
    assert F('5.2')+F('.24')*5-(1/F('5.2')**2+ACC)*25/2>F('5.8')
    assert F('.24')>5*(1/F('5.2')**2+ACC)
    assert F(1,108)+ACC<F('.016')
    assert F('3e-10')*2<F('.8699')*(PAD-PAD**3/6)
    assert F('3e-10')*2<PAD
    assert PAD+obs['displacement']<F('1e-6')
    assert F('.87')**2-PAD**2-(R+F('1e-6'))**2>F('.86')**2
    # If the in-plane longitudinal component is negative, the
    # front projection cannot even reach 1e-6 in magnitude on the
    # positive side. Visibility requires at least .86.
    assert (F('.87')-obs['displacement'])**2-R**2>F('.86')**2
    return dict(force_error=ceil(eps,GRID),angular_cap=RATE,max_b_shift=MAXB)

def meridians(name):
    x,t0,u=input42(False,name)
    caps0=global_caps(x)
    old=json.loads((BASE/'results'/(name+'-ivp.json')).read_bytes())
    first=winding(x);result={}
    for direction,target in [('back',-2400),('forward',13600)]:
        f=HERE/(name+'-v2-'+direction+'.txt')
        assert sha256(f.read_bytes()).hexdigest()==old['chronology'][direction]['sha256']
        h,tail,entries=ve.read_stream(f)
        check=ve.transfer(tail,step=h)
        assert h*check['steps']==target and check['initial']>=F(old['initial'])
        for j,q,k,tau,a0,w,*_ in entries:
            n=first[j]+q if h>0 else first[j]-q-1
            k0=P[j]+str(n)
            assert k0 not in result
            result[k0]=(h*(k+tau),a0,w)
    for n in (78,958,1964,2436):
        t=result['b'+str(n)][0]
        assert -2350<t<13550
        for sign in (-1,1):
            assert 6<sign*(result['b'+str(n+sign)][0]-t)<SEP
    for k in ['h59','h140','h178']:
        assert -2350<result[k][0]<13550
        assert result[k][1]>F('5.2')+PAD
    return result,caps0

def scale(m,o,e):
    # Unknown positive seconds per model time. Use b78 and b958 alone.
    base=o['spitzer']['b958']-o['spitzer']['b78']
    dt=m['b958'][0]-m['b78'][0]
    err=2*MAXB+2*ETA[1]*F('5.802')
    U=div(plus(pt(base),box(2*e)),plus(pt(dt),box(err)))
    assert U[0]>20000 and U[1]<22000
    return U

def radius(mer,dt,is_h):
    _,x,v=mer
    assert 0<dt<=F('4.7')
    k0=x*v
    low=max(F('.6289'),k0-KERR-F('5.8')*dt*ACC)
    high=k0+KERR+F('5.8')*dt*ACC
    if is_h:
        assert low>2 and x>F('5.2')+PAD
        # r'(t0) <= .24 in modulus by the global upper radius and first
        # exit. The centrifugal term ensures r'' > -.016 throughout.
        l=x-PAD-F('.24')*dt-F('.008')*dt**2
        assert l>3
        u=F('5.8')
        if l>F('5.2'):
            # The radial speed argument now applies at all intermediate times.
            u=min(u,x+PAD+F('.24')*dt)
        rate=span(low/u**2,min(RATE,high/l**2))
    else:
        l=max(F('.8699'),x-PAD-V*dt);u=min(F('5.8'),x+PAD+V*dt)
        # Integrate K / (rho_0+V|t|)^2 before bounding mean angular rate.
        slow=max(low/u**2,low/((x+PAD)*(x+PAD+V*dt)))
        rate=span(slow,min(RATE,high/l**2))
    return dict(r=span(l,u),k=span(low,high),omega=rate)

def angle(row,nu):
    l,u=row['r']
    z=V
    if l>F('5.2'):
        z=F('.240001')+V*(R+PAD*100)/l
    sky=F('2e-6')
    slope=(row['k'][0]-(R+F('1e-6'))*V)/u-sky
    assert slope>F('.09')
    vertical=min(R,nu*u+F('1e-6'))
    # Bound |P(q')| in the inclined vertical direction, plus one
    # vector-norm allowance for the full motion of the stellar image.
    vertical_rate=F('5e-6')+PAD+nu*z+sky
    span_y=vertical*vertical_rate/slope+F('5e-7')
    error=span_y/(l*(1-F('.070')**2/6))+PAD
    return min(E0,ceil(error,GRID))

def light(q):
    # D is the relative position at common arrival. |PD| <= R.
    # The planet's absolute projection includes the star at its emission.
    l,u=q['r']
    assert (l-F('5e-7'))**2-R**2>(l-F('.006'))**2
    return span(l-F('.008'),u+F('.003'))

def frontier(m,pair,seconds,U):
    b,h=pair;tb=m[b][0];th=m[h][0]
    # D = (d_h - d_b) = gap/U - (th-tb) + eta*(x_h-x_b).
    raw=diff(div(seconds,U),pt(th-tb))
    D=plus(raw,box(2*ETA[1]*F('5.802')))
    assert absolute(D)<F('.3')
    db=MAXB;dh=db+absolute(D)
    history=[]
    for i in range(12):
        B=radius(m[b],db,False)
        H=radius(m[h],dh,True)
        nu=ceil((R+F('1e-6'))/H['r'][0],GRID)
        assert nu<F('.021')
        be=angle(B,nu);he=angle(H,nu)
        D=plus(raw,product(ETA,diff(light(H),light(B))))
        rb=B['omega'];rh=H['omega']
        # For the common azimuth psi, |psi - omega*d| <= angular error.
        # Remaining angle to the neighbouring b meridian bounds |d_b|.
        theta=min(F('3.14160'),rh[1]*dh+he)
        bound=SEP-(F('6.28318')-theta-be-PAD)/RATE
        assert bound>0
        if rb[0]>rh[1]:
            bound=min(bound,(rh[1]*absolute(D)+be+he)/(rb[0]-rh[1]))
        db=min(db,ceil(bound,GRID))
        dh=min(dh,ceil(db+absolute(D),GRID))
        history.append([db,dh])
    # A reciprocal of a MEAN rate always lies in this interval, including at d=0.
    Q=diff(inv(rh),inv(rb))
    angle_error=he/rh[0]+be/rb[0]
    psi=div(plus(D,box(angle_error)),Q)
    assert Q[0]>0 and db<F('.2') and dh<F('.4')
    return dict(psi_rad=psi,delay_corrected=D,interval_s=seconds,nu=nu,
        b_radius=B['r'],h_radius=H['r'],b_mean=rb,h_mean=rh,
        b_angle=be,h_angle=he,reciprocal_difference=Q,history=history)

def test(m,o,case,e,factor):
    U=scale(m,o,e)
    early=o['spitzer']['h59']-o['spitzer']['b958']
    p=frontier(m,('b958','h59'),plus(pt(early),box(2*e)),U)
    if case=='overlap':
        kind=('b1964','h140')
        ask=(F(210),F(232))
        assert ask[0]<o['jwst23'][kind[1]]-o['jwst23'][kind[0]]<ask[1]
    else:
        kind=('b2436','h178')
        ask=(F(7960),F(8070))
        assert ask[0]<o['incidental'][kind[1]]-o['prime'][kind[0]]<ask[1]
    q=frontier(m,kind,plus(ask,box(factor*e)),U)
    separation=lower(q['psi_rad'][0]-p['psi_rad'][1],GRID)
    return dict(scale=U,spitzer=p,later=q,separation=separation,tolerance=e,gap_multiplier=factor)

def prove(m,o):
    output={}
    for case in ('overlap','incidental'):
        result={}
        for factor in (1,2):
            r=test(m,o,case,300,factor)
            print(case,'gap multiplier',factor,'azimuth intervals at 300 s',
                  [list(map(float,r[k]['psi_rad'])) for k in ('spitzer','later')])
            assert r['separation']>0
            # Fixed grid of sufficient tolerances. The stored examples are
            # strict impossibility tests, not estimates of an optimum.
            last=r
            for e in range(325,1201,25):
                q=test(m,o,case,e,factor)
                if q['separation']<=0:break
                last=q
            print('Exclusion still holds at',last['tolerance'],'s',flush=True)
            result['gap' if factor==1 else 'individual']=dict(initial=r,extended=last)
        output[case]=result
    return output
def check(name):
    o,_=data()
    m,limits=meridians(name)
    return dict(model=SUBJECT[name],field=limits,tests=prove(m,o))
if __name__=='__main__':
    name=sys.argv[1]
    assert name in SUBJECT
    save_or_check(BASE/'results'/('reorient-'+name+'.json'),check(name),'--record' in sys.argv)

