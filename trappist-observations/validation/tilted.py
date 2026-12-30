"""Additional finite-window bounds for the inclined observer. No fit is changed."""
from initial import *
NU=F('.006')
R=F('.048')
V=F('1.26')
B=F('1.35')
PAD=F('1e-8')
SEARCH=F('.009')

def tilted(star):
    # D_y and sqrt(1-nu^2)D_z - nu D_x are the two sky components.
    dx=star['perp_speed'];vz=star['derivative_error'];dz=star['displacement']
    u=star['arrival_lower']
    vertical=PAD+dz+NU*(F('5.8')+dz)
    first=PAD+F('5e-6')+vz+NU*(V+vz)
    # The planar polynomial has zero vertical acceleration. The true
    # acceleration differs by the Lipschitz bound on Df f.
    second=PAD*(F('3.12')**2+13*5)
    assert second<F('8e-7')
    # Star contribution to the vertical component, without any cancellation.
    assert F('.000278')*(V+2*star['speed'])/(1-F('.000278')*star['speed'])<F('.0004')
    assert F('.000278')*(F('1.34')+star['accel']*(1+F('1.0004')**2))/(1-F('.000278')*star['speed'])<F('.0004')
    second+=star['accel']*(1+F('1.0004')**2)+star['speed']*F('.0004')+NU*B
    mid=F('.0035')
    y=vertical*first/dx
    assert y+dz<mid
    loss=(mid+dz+vertical)*(V+vz)*F('.000278')*(F('1.34')+star['accel'])/u**3
    rate=(dx**2-(mid+dz)*B-vertical*second)/(2-u)**2-loss
    assert rate>F('.003')
    front=F('.86')*(1-NU**2)-NU*PAD-dz
    assert front>F('.85') and vertical+y<R and F('.062')-dz>R
    return dict(nu=NU,front=down(front),impact=up(vertical+y),sector_rate=down(rate),
        central=mid,sky_1=up(y),sky_2=up(vertical),derivative_2=up(first),acceleration_2=up(second))

def root(h,step,tau,x,v,star,origin,unit,cap):
    t=h*(step+tau)
    eps=F('3e-10')
    assert eps>F('2e-10')+F('1e-11')+F('1e-13')*5
    dx=v-F('.013')
    dz=star['displacement']
    assert dx>0 and F('.013')>eps+F('5e-6')+F('1.34')*SEARCH+star['derivative_error']
    vertical=PAD+dz+NU*(x+eps+V*SEARCH+dz)
    bound=vertical*cap['derivative_2']/dx
    width=up((eps+dz+bound)/dx+F('1e-10'))
    assert 0<width<SEARCH and dx*width>eps+dz+bound
    cost=eps+V*width
    assert cost<F('.062') and x-cost>0
    front=(1-NU**2)*(x-cost)-PAD*NU-dz
    rate=(dx**2-B*bound-cap['acceleration_2']*vertical)/(2-star['arrival_lower'])**2
    assert rate>F('.03') and front>F('.85')
    # Include the whole signed light delay from the moving emitter.
    delta=cost+NU**2*x+NU*PAD+star['position']
    bjd=a(origin)+a(unit)*(a(t)+ball(width)-a(LAM).sqrt()*(a(x)+ball(delta)))
    return dict(t=t,half_model=width,min_front=down(front),min_arrival_slope=down(rate),
                date=pair(bjd,10**12),sign_slack=down(dx*width-eps-dz-bound,10**18))

def enclose(name):
    import verify as v
    from roots import catalog
    x,origin,unit=input42(False,name)
    caps(x)
    first=winding(x)
    star=observer();cap=tilted(star)
    signed={}
    wanted={p+str(n) for rows in catalog().values() for p,n,*_ in rows}
    assert len(wanted)==225
    sample={}
    timelog=json.loads((BASE/'results'/(name+'-ivp.json')).read_bytes())
    for direction in ['back','forward']:
        path=HERE/(name+'-v2-'+direction+'.txt')
        h,tail,events=v.read_stream(path)
        assert timelog['chronology'][direction]['sha256']==sha256(path.read_bytes()).hexdigest()
        q=v.transfer(tail,step=h)
        assert F(timelog['initial'])<=q['initial']
        signed[direction]=q['initial']
        for i,num,step,tau,X,V0,*_ in events:
            n=first[i]+num if h>0 else first[i]-1-num
            key=P[i]+str(n)
            if key not in wanted:continue
            assert key not in sample and abs(h*(step+tau))<abs(h)*q['steps']-F('.02')
            result=root(h,step,tau,X,V0,star,origin,unit,cap)
            lo,hi=map(F,result['date'])
            l,u=map(F,timelog['samples'][key]['date'])
            assert lo<l<u<hi and result['sign_slack']>0
            sample[key]=result
    assert set(sample)==wanted and min(signed.values())==F(timelog['initial'])
    difference=(interval(sample['h140']['date'])-interval(sample['b1964']['date']))*86400
    print(name,'inclined gap seconds',difference,'worst width s',max(float((F(r['date'][1])-F(r['date'][0]))*86400) for r in sample.values()))
    return dict(observer=cap,initial=timelog['initial'],samples=sample,gap_s=pair(difference,10**6))

if __name__=='__main__':
    if sys.argv[1]=='pilot':
        import verify as v
        x,t0,u=input42()
        s=observer();c=tilted(s)
        print(c)
        h,tail,events=v.read_stream(HERE/'ray-1280.txt')
        v.transfer(tail,step=h)
        for i,j,k,t,X,V0,*extra in events:root(h,k,t,X,V0,s,t0,u,c)
        print('Inclination and root test passed',len(events))
    else:
        name=sys.argv[1]
        assert name in SUBJECT
        save_or_check(BASE/'results'/(name+'-tilted.json'),enclose(name),'--record' in sys.argv)

