"""Independent rational verification of log factors, disk inclusions and both barriers."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import json
from math import factorial,isqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent
PIN='4cf0359fb9853fab6e930dfdf9dcb19e062459e3b63efdf3d8719f66c893c9d6'
def require(ok,reason):
    if not ok:raise ValueError(reason)
def checked(path,pin):
    data=path.read_bytes()
    require(sha256(data).hexdigest()==pin,'Hash mismatch '+path.name)
    return data
path=HERE.parent/'trappist-spatial-returns'/'audit.py'
checked(path,'85c970b8be6bec272f925859e542e2e36f9563b57c13e2b349b00cf426582b44')
spec=importlib.util.spec_from_file_location('_nominal_audit',path)
audit=importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
poly=audit.polynomial
def scalar(record):
    return {k:F(v) for k,v in record.items() if type(v) in (int,str)}
def expbound(x):
    require(0<x<6,'exponential range')
    return sum(x**k/factorial(k) for k in range(48))+x**48/factorial(48)/(1-x/49)

def disks(doc):
    g=scalar(doc['geometry'])
    h=scalar(doc['field'])
    ell=h['levels2']*g['level']
    require(ell*h['pad']<1,'lift uniqueness')
    L=h['log']
    require(expbound(L*F('1.05'))<=g['growth'],'growth')
    require(144*(expbound(3*L*F('1.05'))-1)/(3*L)<=g['weight'],'weight')
    for row in doc['disks']:
        d=scalar(row)
        r,v,z,w=[d[k] for k in ('radius','lift','linear_plus_error','event')]
        lift=ell*v*v/2
        require(v>g['embed']+r*lift and v*r<h['pad'],'lift')
        force=lift+h['second']*z*z*g['weight']/2
        require(g['prefix']+g['segment']*r*force<z,'trajectory')
        require(g['growth']*z<=d['tube'] and r*d['tube']<h['pad'],'field tube')
        short=h['event2']*(z*z+w*w)/2
        require(w>g['event_linear']+r*(g['event_suffix']*force+g['event']*short),'event inclusion')
        require(r*r*(z*z+w*w)<h['event_domain']**2,'event domain')
        require((r*g['event']*h['event2'])**2*(z*z+w*w)<=d['event_contraction']**2<1,'event contraction')
        require(z+r*short<=d['endpoint'] and d['endpoint']*r<h['pad'],'lift identification')
        require(g['suffix']*force+g['extract']*short<=d['beta'],'return remainder')
    form=scalar(doc['form'])
    v=form['chart_image']/form['form_radius']
    require(v>g['embed']+ell*v*v*form['form_radius']/2 and form['chart_image']<h['pad'],'form chart')
    # Enclose the small root directly without using rounded diagnostics.
    scale=10**50
    c=1-F(isqrt((1-2*ell*form['form_radius']*g['embed'])*scale**2//1),scale)
    require(0<c<=form['derivative_ratio']<1 and (c/ell)>=form['form_radius']*g['embed']+c*c/(2*ell),'derivative ratio')
    e=g['embed']*c/(1-c)
    require(10**11*g['mass_max']*e*(2*g['embed']+e)<=form['form_variation'],'pullback change')
    return g,h,form

def majorants(doc,g,form):
    rows=doc['disks']
    R=max(F(t['radius']) for t in rows)
    def coeff(k):
        return min(F(t['beta'])*R*(R/F(t['radius']))**(k-2) for t in rows)
    f=[0,1]+[coeff(k) for k in range(2,12)]
    tau=R*min(F(t['beta']) for t in rows if F(t['radius'])==R)
    a,b=g['angle_hi'],g['angle_lo']
    require(a==F('.51') and 0<b<=1/g['inverse_angle'] and 11*a<6,'angle limits')
    omega=[1/b]+[form['form_variation']*(R/form['form_radius'])**k for k in range(1,10)]
    z=[0,a]
    p=[0,0,1]
    for k in range(2,11):
        inv=audit.average_inverse((k+1)*a/2)
        z.append(audit.upward(inv*(f[k]+audit.flow_known(z,k))))
        p.append(audit.upward(F(2,k+1)*sum(omega[j]*z[k-j] for j in range(k))))
    return R,f,tau,p

def barrier(doc,g,h,inputs,n,corrupt):
    R,f,tau,p=inputs
    record=scalar(doc['results'][str(n)])
    require(record['returns']==n and record['degree']==11,'return count or degree')
    start=record['free_start']*g['extract']
    r=record['outer']
    require(0<start==record['start']<=r<R and r*g['embed']<=record['free_outer'],'norm conversion')
    d=scalar(next(t for t in doc['disks'] if F(t['radius'])==record['disk']))
    require(d['radius']>=r,'control disk')
    for key in ('endpoint','event','tube'):
        require(d[key]*r<=record[key],key)
    require(d['lift']*r<=record['lifted_outer'],'full lift')
    t=r/R
    u=poly(f,t)+tau*t**12/(1-t)
    end=min([R*u]+[r*(1+r*F(q['beta'])) for q in doc['disks'] if F(q['radius'])>=r])
    require(end<=record['outgoing']<R,'tentative iterate outside analytic chart')
    x=record['image_lift']
    require(g['embed']*end+g['level']*h['levels2']*x*x/2<x<h['pad'],'outgoing lift')
    residual=poly(p,u)
    power=[F(1)]+[F(0)]*11
    for k in range(1,12):
        power=[sum(power[i-j]*f[j] for j in range(i+1)) for i in range(12)]
        residual-=p[k]*poly(power,t)
    H=r*r*(1-poly(p[3:],end/R)*end/R)
    require(residual>0 and H>0,'energy comparison')
    if corrupt:start*=F(101,100)
    ratio=start**2*(1+poly(p[3:],start/R)*start/R)/H
    test=ratio**10*(1+5*n*R**2*residual/H)**2
    require(test<1,f'{n} returns fail. Barrier ratio {float(test):.12g}')
    print(n,'returns. Independent barrier ratio',format(float(test),'.14g'))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--corrupt',action='store_true',help='increase million-return launch radius by 1% in memory')
    args=parser.parse_args()
    doc=json.loads(checked(HERE/'cell.json',PIN))
    for path,pin in doc['sources'].items():checked(HERE/path,pin)
    g,h,form=disks(doc)
    inputs=majorants(doc,g,form)
    barrier(doc,g,h,inputs,1000,False)
    barrier(doc,g,h,inputs,1000000,args.corrupt)

