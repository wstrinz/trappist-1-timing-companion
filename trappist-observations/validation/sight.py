"""Refine the inclined chronology using signed longitudinal speed bounds.

Each R record includes the projected position of the *other* planets.
Use the acceleration on the whole intervening arc in the secant test.
No observation is used to determine a velocity.
"""
import sys
from pathlib import Path
from verify import *
import tilted as inc
sys.path.insert(0,str(BASE/'checks'))
from reorient import global_caps
from exclude import lower,ceil
from bisect import bisect_left
E=F('3e-10')
NU=inc.NU
V=inc.V
PA=F('1.34')
ERR=F('.006')

def records(path):
    h,total,rows=read_stream(path)
    transfer(total,step=h)
    points={}
    for line in path.read_text().splitlines():
        if not line.startswith('R '):continue
        kind,i,n,k,t,x,v,*other=line.split()
        time=h*(int(k)+F(t))
        X=list(map(F,other[::2]))
        X.insert(int(i),F(x))
        assert len(X)==7 and max(map(abs,X))<F('5.8')+E
        if time in points:
            assert max(abs(q-z) for q,z in zip(X,points[time],strict=True))<=2*E
        points[time]=X
    return h,rows,points

def project(time,i,x,v,samples,keys):
    # Intersect an unconditional speed bound with neighboring secants.
    y=v-E-F('5e-6')
    assert 0<y<V
    limit=ceil(sqrt_up(V**2-y**2),10**12)
    lo=-limit;hi=limit
    evidence=[]
    ix=bisect_left(keys,time)
    assert time==keys[ix]
    for k in [ix-1,ix+1,ix-2,ix+2]:
        if k<0 or k>=len(keys):continue
        t1=keys[k]
        x1=samples[t1][i]
        h=t1-time;d=abs(h)
        if not F('1e-5')<d<F('6.5'):continue
        a=max((x+x1-V*d)/2,min(x,x1)-PA*d*d/8)-E
        if a<=0:continue
        a=max(a,min(x,x1)-E-ERR*d*d/8)
        b=min(F('5.8'),x+3*E+V*d)
        l=min(PA,1/max(F('.87'),a)**2+ERR)
        u=ERR-a/b**3
        assert 0<a<=b and -l<=u
        sec=(x1-x)/h
        vl=lower(sec-2*E/d-max(-h*l,h*u)/2,10**12)
        vh=ceil(sec+2*E/d-min(-h*l,h*u)/2,10**12)
        if lo<vl or hi>vh:
            lo=max(lo,vl);hi=min(hi,vh)
            evidence.append(dict(time=t1,x=x1,min_x=lower(a,10**12),range=[vl,vh]))
        assert lo<=hi
    return dict(initial=limit,x_speed=(lo,hi),used=evidence)

def refine(t,x,v,sx,speed,star,cap,epoch,u,nu=NU):
    # Use the same global increasing sector as tilted.py. A second
    # interval is obtained from direct signs with a better vertical rate.
    assert 0<=nu<=NU
    r=inc.SEARCH
    dz=star['displacement'];dv=star['derivative_error']
    for _ in range(4):
        floor=v-E-F('5e-6')-dv-PA*r
        w=min(V,speed+PA*r)
        z=inc.PAD+dz+nu*(x+E+w*r+dz)
        rate=inc.PAD+F('5e-6')+dv+nu*(w+dv)
        assert floor>F('.16')
        y=z*rate/floor
        need=E+dz+y
        width=ceil(need/floor,10**16)+F('1e-10')
        assert width<=r and width*floor>need
        r=width
    cost=E+w*r
    assert E+V*r<F('.062') and y+dz<cap['central']
    front=(1-nu**2)*(x-cost)-nu*inc.PAD-dz
    slope=(floor**2-inc.B*y-z*cap['acceleration_2'])/(2-star['arrival_lower'])**2
    assert front>F('.85') and slope>F('.03') and z+y<inc.R
    st=sum(MASSES)*E+abs(t)*star['bary_drift']+star['speed']*r
    delta=cost+st+nu**2*(x+cost+star['position'])+nu*(inc.PAD+star['position'])
    bjd=a(epoch)+a(u)*(a(t)+ball(r)-a(LAM).sqrt()*(a(x+sx)+ball(delta)))
    return dict(t=t,half_model=r,date=pair(bjd,10**12),
        min_front=down(front),min_arrival_slope=down(slope),max_impact=up(z+y),
        sign_slack=down(floor*width-need,10**18))

def collect(x,epoch,u,files,keys,old=None):
    global_caps(x)
    star=observer();cap=inc.tilted(star)
    assert E>F('2e-10')+F('1e-11')+5*F('1e-13')
    first=winding(x)
    result={};samples={};points={}
    for side,path in files.items():
        h,events,aux=records(path)
        horizon=F(160 if side=='pilot' else 2400 if side=='back' else 10000 if files[side].parent.name in ('profile','widths','joint') else 13600)
        assert h*int(path.read_text().splitlines()[0].split()[-1])==(-horizon if side=='back' else horizon)
        assert not set(samples)&set(aux)
        samples.update(aux)
        for i,n,k,tau,X,v,sx,*_ in events:
            key=P[i]+str(first[i]+(n if h>0 else -1-n))
            if keys is not None and key not in keys:continue
            assert F('.02')<abs(h*(k+tau))<horizon-F('.02')
            assert key not in points
            points[key]=(h,k,tau,i,X,v,sx)
    ts=sorted(samples)
    for key,(h,k,tau,i,X,v,sx) in points.items():
        t=h*(k+tau)
        assert min(ts)-1<t<max(ts)+1
        test=project(t,i,X,v,samples,ts)
        speed=max(map(abs,test['x_speed']))
        new=refine(t,X,v,sx,speed,star,cap,epoch,u)
        base=inc.root(h,k,tau,X,v,star,epoch,u,cap)
        if old is not None:assert list(map(F,old[key]['date']))==list(map(F,base['date']))
        l,r=map(F,new['date']);a0,b0=map(F,base['date'])
        assert a0<l<r<b0 and new['sign_slack']>0
        result[key]=dict(**new,projection=test)
    if keys is not None:assert set(result)==set(keys)
    return result

def run(name):
    def read(k):return json.loads((BASE/'results'/(k+'.json')).read_bytes())
    if name=='pilot':
        x,o,u=input42()
        files={'pilot':HERE/'ray-1280.txt'}
        digest={'pilot':read('bands-pilot')['arcs']['pilot']['digest']}
        old=None
    elif name in ('profile','widths','joint'):
        q=read('witness' if name=='profile' else name)
        ref=read('profile' if name=='profile' else name+'-input')
        stream=(BASE/name/'state.txt').read_bytes()
        assert sha256(stream).hexdigest()==ref['input_sha256']
        x=list(map(F,stream.splitlines()[0].decode().split()))
        o,u=F(ref['t0']),F(ref['unit'])
        files={key:BASE/name/(key+'.txt') for key in ('back','forward')}
        digest={key:q['arcs'][key]['ledger']['sha256'] for key in files}
        old=q['tilt']['rows']
        assert len(old)==159
    else:
        x,o,u=input42(False,name)
        q=read('bands-'+name)
        files={key:HERE/(name+'-v2-'+key+'.txt') for key in ('back','forward')}
        digest={key:q['arcs'][key]['digest'] for key in files}
        old=read(name+'-tilted')['samples']
        assert len(old)==225
    assert all(sha256(p.read_bytes()).hexdigest()==digest[k] for k,p in files.items())
    rows=collect(x,o,u,files,set(old) if old else None,old)
    def maximum(data,p):
        return ceil(max((F(v['date'][1])-F(v['date'][0]))*43200 for k,v in data.items() if k[0]==p))
    by={}
    for p in P:
        by[p]=dict(events=sum(k.startswith(p) for k in rows),
          secants=sum(bool(row['projection']['used']) for k,row in rows.items() if k[0]==p),
          new_s=maximum(rows,p),old_s=maximum(old,p) if old else None,
          x_rate=max(max(map(abs,r['projection']['x_speed'])) for k,r in rows.items() if k[0]==p))
    print(name,'inclined half widths, upper seconds',[(p,float(z['new_s'])) for p,z in by.items()])
    return dict(rows=rows,nu=NU,planet=by,streams=digest)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Require assertions')
    name=sys.argv[1]
    assert name in ('pilot','profile','widths','joint',*SUBJECT)
    save_or_check(BASE/'results'/('sight-'+name+'.json'),run(name),'--record' in sys.argv)
