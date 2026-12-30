"""Rational coverage, scalar lift, continuous-time and energy checks. No FLINT or NumPy."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import json
from math import factorial,isqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent
PIN='d8615040333329b87bbaad2b4aa74f201673cc1a5251736b034829fa6662fee6'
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
    require(0<x<7,'exponential range')
    return sum(x**k/factorial(k) for k in range(48))+x**48/factorial(48)/(1-x/49)


def cover(doc,missing):
    v=json.loads((HERE.parent/'trappist-full-orbit/full-range-certificate.json').read_bytes())
    coverage=doc['coverage']
    cells=coverage['cells'].copy()
    if missing:del cells[4]
    base,step=F('0.000013073'),F('1e-8')
    require(coverage['mass_interval']==v['mass_interval']==['0.000013063','0.000013083'],'mass range')
    edges=['-1','-2/3','-1/2','-1/3','0','1/3','1/2','2/3','1']
    require(coverage['normalized_edges']==v['normalized_edges']==edges,'knots')
    face=F(-1)
    for j,record in enumerate(cells):
        lo,hi=map(F,record['interval'])
        require(lo==face and lo<hi,f'Missing mass cell at s={face}. Next lower endpoint is {lo}')
        require(record['index']==j and record['interval']==v['cells'][j]['interval']==edges[j:j+2],'cell ID')
        require(list(map(F,record['mass_interval']))==[base+step*lo,base+step*hi],'planet-d conversion')
        c=v['cells'][j]
        require(0<=F(c['q'])<1 and F(c['Y'])<(1-F(c['q']))*F('1e-16'),'contracting tube')
        for mode in ('planar','normal'):
            require(len(c['derivative_bounds'][mode])==72,'all seam records')
        face=hi
    require(len(cells)==8 and face==1 and coverage['selected']==list(range(8)),'8 cells')
    require(len(coverage['joins'])==len(v['joins'])==7,'7 joins')
    for j,(s,t) in enumerate(zip(coverage['joins'],v['joins'])):
        x=F(edges[j+1])
        require(F(s['normalized_mass'])==x==F(t['normalized_mass']),'common endpoint')
        require(F(s['mass'])==F(t['mass'])==base+step*x,'join mass')
        require(max(F(t[k]) for k in ('left_distance_upper','right_distance_upper'))<
                F(t['common_uniqueness_radius'])==F('1e-16'),'join uniqueness')
    print("8 closed mass cells with all 7 joins")

def geometry(doc,frames):
    g,h,form=(scalar(doc[k]) for k in ('geometry','field','form'))
    ell=g['level']*h['levels2']
    require(ell*h['pad']<1,'lift uniqueness')
    L=h['log']
    require(expbound(L*F('1.05'))<=g['growth'],'growth')
    for block in ('planar','normal'):
        rec=frames[block]
        spectrum=rec['spectrum']
        y=g['angle_hi']/2
        chord=2*(y-y**3/6+y**5/120-y**7/5040)
        require(0<y<1 and max(map(F,spectrum['chords']))==F(spectrum['chord'])<chord,'spectral bound')
        require(len(spectrum['chords']) in (8,32,128),'angle cover')
        require(F(rec['metric_defect'])<1 and F(rec['frame_defect'])<1,'metric inclusion')
        for k in ('extract','embed','inverse_angle'):
            require(0<F(rec[k])<=g[k],'norm or inverse angle')
    v=form['chart_image']/form['form_radius']
    require(v>g['embed']+ell*v*v*form['form_radius']/2 and form['chart_image']<h['pad'],'form chart')
    # Enclose the small root directly without using rounded diagnostics.
    scale=10**50
    c=1-F(isqrt((1-2*ell*form['form_radius']*g['embed'])*scale**2//1),scale)
    require(0<c<=form['derivative_ratio']<1 and (c/ell)>=form['form_radius']*g['embed']+c*c/(2*ell),'derivative ratio')
    e=g['embed']*c/(1-c)
    require(10**11*g['mass_max']*e*(2*g['embed']+e)<=form['form_variation'],'pullback change')
    return g,h,form


def up(x):
    return F(-(-x*10**24//1),10**24)

def sqrt_upper(x):
    return F(1+isqrt(x*10**24//1),10**12)

def linear_data(fr):
    def both(key):
        return [max(map(F,v)) for v in zip(fr['normal'][key],fr['planar'][key],strict=True)]
    segments=[[max(map(F,v)) for v in zip(p,q,strict=True)]
              for p,q in zip(fr['planar']['segments'],fr['normal']['segments'],strict=True)]
    require(len(segments)==73 and all(len(v)==j+1 and v[-1]==1 for j,v in enumerate(segments)),'knot cover')
    return (segments,both('prefixes'),both('suffixes'),list(map(F,fr['planar']['event_suffixes'])))

def convolve(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for j,v in enumerate(p):
        for k,w in enumerate(q):out[j+k]+=v*w
    return out

def disk_test(doc,g,h,frames):
    seg,pr,suf,ev=linear_data(frames)
    ell=g['level']*h['levels2']
    blocks=[list(map(F,row)) for row in doc['field']['event2_blocks']]
    mix=sqrt_upper(sum(x*x for x in blocks[0][1:]))
    q=scalar(doc['rotation']['quadratic'])
    records=list(map(scalar,doc['rotation']['integrals']))
    require(len(records)==73,'all rotation records')
    for i,row in enumerate(records):
        count=1 if i in (0,72) else 2
        require(row['duration']>=count*F('1.05'),'half-panel cover')
        for k in range(1,5):
            L=k*h['log']
            require(row[str(k)]>=count*(expbound(L*F('1.05'))-1)/L,'exponential moment')
    cubic=F(doc['rotation']['third_tail'])
    gains=[[list(map(F,p)) for p in t] for t in doc['body']['rows']]
    linear=list(map(F,doc['body']['linear']))
    require(len(gains)==len(linear)==73,'body record length')
    for primitive in (False,True):
        group=doc['rotation'] if primitive else doc['methods']['body']
        for entry in group['rows']:
            r=scalar(entry)
            radius=r['radius']
            v=r['lift']
            initial=up(ell*v*v/2)
            require(g['embed']+radius*initial<v and v*radius<h['pad'],'level chart')
            if primitive:initial+=records[0]['primitive']
            pre=[]
            correction=list(map(F,entry['correction']))
            pointwise=list(map(F,entry['pointwise']))
            require(len(correction)==len(pointwise)==73 and max(pointwise)==r['tube'],'pointwise cover')
            fixed=initial*suf[0]
            if primitive:fixed+=q['jumps']+g['extract']*records[-1]['primitive']
            higher=F(0)
            for i,c in enumerate(correction):
                earlier=seg[i][0]*initial+sum(l*t for l,t in zip(seg[i][:-1],pre,strict=True))
                if primitive:
                    row=records[i]
                    moments=[row['duration']]+[row[str(k)] for k in range(1,5)]
                    p=[row['primitive'],c]
                    x=[row['linear']+p[0]*radius,c*radius]
                    # Direct polynomial convolution in exp(L|t|).
                    def excess(s):
                        def integrate(w):
                            return sum(a*b for a,b in zip(w,moments[s:]))
                        return up(row['mixed']*radius*integrate(p)+h['second']*radius**2/2*integrate(convolve(p,p))+
                                  cubic*radius*integrate(convolve(convolve(x,x),x)))
                    force=g['growth']*row['face']+row['raw']*moments[1]+excess(1)
                    fixed+=row['projected']*row['duration']
                    higher+=row['dual']*excess(0)
                    envelope=poly(x,g['growth'])
                else:
                    force=poly(gains[i][0],radius*c)
                    fixed+=poly(gains[i][1],radius*c)
                    envelope=linear[i]+g['growth']*radius*c
                require(earlier+force<c,'internal trajectory inclusion')
                require(envelope<=pointwise[i] and pointwise[i]*radius<h['pad'],'half-panel displacement')
                pre.append(up(force) if primitive else force)
            z,w=r['linear_plus_error'],r['event']
            terminal=correction[-1]+(records[-1]['primitive'] if primitive else 0)
            require(pr[-1]+radius*terminal<=z,'fixed-time terminal bound')
            event_err=(g['event']*terminal if primitive else ev[0]*initial+sum(b*y for b,y in zip(ev,pre,strict=True)))
            short=blocks[0][0]*z*z/2+mix*z*w+h['event2']*w*w/2
            require(g['event_linear']+radius*(event_err+g['event']*short)<w,'signed correction')
            require(radius**2*(w*w+z*z)<h['event_domain']**2,'event domain')
            require((radius*g['event']*h['event2'])**2*(z*z+w*w)<=r['event_contraction']**2<1,'contraction')
            require(z+radius*short<=r['endpoint'] and r['endpoint']*radius<h['pad'],'endpoint')
            require(fixed+higher+g['extract']*short<=r['beta'],'nonlinear remainder')
            if primitive:
                require(higher<=r['higher_integral'] and g['extract']*short<=r['short_event'] and
                        (initial-records[0]['primitive'])*suf[0]<=r['transported_lift'],'Cauchy parts')


def majorants(doc,g,form):
    primitive=doc['rotation']['rows']
    rows=doc['methods']['body']['rows']+primitive
    R=max(F(t['radius']) for t in rows)
    require(R==max(F(t['radius']) for t in primitive)<form['form_radius'],'analytic union')
    def bound(k,terms):
        def coeff(tag):
            return min(F(t[tag])*R*(R/F(t['radius']))**(k-2) for t in terms if tag in t)
        return min(coeff('beta'),sum(coeff(key) for key in ('higher_integral','short_event','transported_lift')))
    q=scalar(doc['rotation']['quadratic'])
    f=[0,1,min(R*q['beta2'],min(F(t['beta'])*R for t in rows))]+[bound(k,rows) for k in range(3,12)]
    tau=bound(12,[t for t in rows if F(t['radius'])==R])
    a,b=g['angle_hi'],g['angle_lo']
    require(a==F('.51') and 0<b<=1/g['inverse_angle'] and 11*a<6,'log factors')
    omega=[1/b]+[form['form_variation']*(R/form['form_radius'])**k for k in range(1,10)]
    omega[1]=min(omega[1],R*q['form_derivative'])
    z=[0,a]
    p=[0,0,1]
    for k in range(2,11):
        inv=audit.average_inverse((k+1)*a/2)
        z.append(audit.upward(inv*(f[k]+audit.flow_known(z,k))))
        p.append(audit.upward(F(2,k+1)*sum(omega[j]*z[k-j] for j in range(k))))
    return R,f,tau,p,rows

def barrier(doc,g,h,inputs,n,corrupt):
    R,f,tau,p,rows=inputs
    record=scalar(doc['results'][str(n)])
    require(record['returns']==n and record['degree']==11,'return count or degree')
    start=record['free_start']*g['extract']
    r=record['outer']
    require(0<start==record['start']<=r<R and r*g['embed']<=record['free_outer'],'norm conversion')
    row=next(t for t in doc['rotation']['rows'] if F(t['radius'])==record['disk'])
    d=scalar(row)
    require(d['radius']>=r and r*d['endpoint']<=record['endpoint']<h['pad'],'control disk')
    require(d['lift']*r<=record['lifted_outer'],'full lift')
    t=r/R
    u=poly(f,t)+tau*t**12/(1-t)
    end=min([R*u]+[r*(1+r*F(q['beta'])) for q in rows if F(q['radius'])>=r])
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
    ratio=start**2*(1+poly(p[3:],start/R)*start/R)/H
    test=ratio**10*(1+5*n*R**2*residual/H)**2
    require(test<1,f'{n} returns fail. Barrier ratio {float(test):.12g}')
    print(n,'returns. Independent barrier ratio',format(float(test),'.14g'))


    # Independent continuous-time test. A failed control must reach here
    # with all the return inequalities still valid.
    fixed=max(r*F(x) for x in row['pointwise'])
    w=d['event']*r
    require(w<=record['event']<h['event_domain'] and h['log']*w<1,'extra flight time')
    extended=d['linear_plus_error']*r/(1-h['log']*w)
    require(max(fixed,extended)<h['pad'],'extension first exit')
    require(record['extension']>=extended and record['fixed']>=fixed,'tube components')
    require(max(extended,fixed)<=record['orbit'],'distance to the reference orbit')
    require(record['alignment_cost']**2>=(h['state']**2+h['size']**2)*w*w,'continuous gauge interpolation')
    claim=record['claimed_continuous']
    if corrupt:
        # Keep the recorded initial ball, return bounds, spectrum and energy.
        # This radius still covers every returned point, but misses a half-panel.
        claim=(record['lifted_outer']+fixed)/2
        require(record['lifted_outer']<claim<fixed,'control must isolate between-return failure')
    require(fixed<=claim,
            f'Between-return bound fails. Half-panel envelope {float(fixed):.13g} exceeds {float(claim):.13g} although all returns pass')
    require(record['orbit']+record['alignment_cost']<=record['continuous']<=claim<h['pad'],'aligned flow tube')
    print(n,'returns. Continuous radius',format(float(claim),'.10g'))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    opts=parser.add_mutually_exclusive_group()
    opts.add_argument('--missing-cell',action='store_true',help='Drop [0,1/3] in normalized mass after loading')
    opts.add_argument('--break-tube',action='store_true',help='Use a smaller flow radius that still covers the returned points')
    args=parser.parse_args()
    doc=json.loads(checked(HERE/'range.json',PIN))
    for name,pin in doc['sources'].items():checked(HERE/name,pin)
    cover(doc,args.missing_cell)
    frames=json.loads((HERE/'frames.json').read_bytes())
    g,h,form=geometry(doc,frames)
    disk_test(doc,g,h,frames)
    inputs=majorants(doc,g,form)
    barrier(doc,g,h,inputs,1000,False)
    barrier(doc,g,h,inputs,1000000,args.break_tube)

