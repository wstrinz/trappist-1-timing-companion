"""Unrestricted positive clocks for the repeating Spitzer and b forecast bounds.

Rational elimination only. The cycle counts are consequences. A model
with a submultiple of the usual period must also pass signed phase tests.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import angles
from exclude import *
from hashlib import sha256
if not __debug__:raise RuntimeError('Enable assertions')
T=86400
digits=10**15
def enclose(x,y):
    assert x<=y
    return lower(x,digits),ceil(y,digits)
def joined(items):
    intervals=[]
    for lo,hi in sorted(items):
        if intervals and lo<=intervals[-1][1]:
            intervals[-1]=(intervals[-1][0],max(hi,intervals[-1][1]))
        else:intervals.append((lo,hi))
    return intervals
def meet(items,others):
    return joined([(max(a,c),min(b,d)) for a,b in items for c,d in others if max(a,c)<=min(b,d)])
def times(path):return json.loads((HERE/'results'/(path+'.json')).read_bytes())
def gain(d,i):
    rows=[c[i] for c in d['cells']]
    return min(F(q['gain'][0]) for q in rows),max(F(q['gain'][1]) for q in rows)
def alpha(d,i):
    # Width of a correction difference in turns. Enlarge the signed
    # propagation contribution to allow both signs.
    e=d['event'][i]
    return ceil(max(F(q[i]['residual'][1])-F(q[i]['residual'][0])+2*F(e['half_turns'])+
           2*F(q[i]['gain'][1])*F(e['delay_model'])/150 for q in d['cells']),digits)
def kset(delta,budget,a,period):
    l,h=period
    assert delta>budget>=0 and 0<a<1 and h>=l>0
    return range(-((a-(delta-budget)/h)//1),((delta+budget)/l+a)//1+1)
def cuts(periods,events,error):
    # 'events' ordered by measured time. Their cycle numbers are unused.
    result=periods
    history=[]
    for i,j in [(i,i+1) for i in range(len(events)-1)]+[(0,j) for j in range(2,len(events))]+[
                                (j,len(events)-1) for j in range(1,len(events)-2)]:
        x,u,_=events[i]
        y,v,_=events[j]
        e=u+v
        out=[]
        for p in result:
            for k in kset(y-x,e,error,p):
                assert k>0
                l=max(p[0],(y-x-e)/(k+error));h=min(p[1],(y-x+e)/(k-error))
                if l<=h:out.append(enclose(l,h))
        result=joined(out)
        history.append(len(result))
        if not result:break
    return result,history
def ratios(period,events,error):
    # Only here use printed integers. Every surviving difference from
    # the first must be the same multiple of the printed difference.
    x,u,n=events[0]
    clocks=[list(kset(y-x,u+v,error,period)) for y,v,m in events[1:]]
    possible=[F(v[0],m-n) if len(v)==1 else None for v,(_,_,m) in zip(clocks,events[1:],strict=True)]
    q=possible[0]
    good=q is not None and q.denominator==1 and q>=1 and all(w==q for w in possible)
    return dict(multiple=int(q) if good else None,differences=clocks)
def coarse(d,planet_data,alpha_b=None):
    sample=[r for p,v in planet_data.items() for r in v]
    a,b,_=min(sample);x,y,_=max(sample)
    span=x-y-a-b
    # 150 < T_model, |emission time|<=18500. The largest possible
    # dimensionless light delay is below .0016 for every planet.
    assert max(F(e['delay_model']) for e in d['event'])<F('.0016')
    l=150*span/F('37000.0032')
    bplanet=planet_data['b']
    first,last=min(zip(bplanet,bplanet[1:]),key=lambda z:z[1][0]-z[0][0])
    gap=last[0]-first[0]+last[1]+first[1]
    assert gap>2*(last[1]+first[1])
    h=gain(d,0)[1]*gap/(1-(alpha(d,0) if alpha_b is None else alpha_b))
    return enclose(l,h)
def regroup(d,i,box,events,err=None):
    g,G=gain(d,i)
    if err is None:err=alpha(d,i)
    w=[enclose(l/G,h/g) for l,h in box]
    p,n=cuts(joined(w),events,err)
    return dict(proposed=w,periods=p,counts=n,width=err,gain=(g,G),
                scales=meet(box,[enclose(g*l,G*h) for l,h in p]))
def for_spitzer(d,without_f_minus_1=False):
    assert 22050**2>2*157*1225**2 and 22050>2*3191
    rows=read('inputs/spitzer.json')['observations']
    if without_f_minus_1:
        rows=[r for r in rows if r[:2]!=['f',-1]]
        assert len(rows)==156 and all(F(e)*52*T<=F('5391.36') for q,n,t,e in rows)
    data={p:sorted((F(t)*T,F(11025),n) for q,n,t,e in rows if p==q) for p in P}
    # Each use of two errors costs at most 22050 seconds. No underlying
    # individual error assumption is made for the pooled RMS result.
    limits=coarse(d,data)
    print('Any positive clock, initial scale in days',*[float(x/T) for x in limits])
    order='fegdh'
    history={};current=[limits]
    for p in order:
        q=regroup(d,P.index(p),current,data[p])
        history[p]=q;current=q['scales']
        print(p,'number of possible intervals',len(current),[round(float(x/T),5) for x,_ in current][:20])
    branches=[]
    for interval in current:
        piece={}
        for p in order:
            q=history[p];g,G=q['gain']
            windows=meet(q['periods'],[enclose(interval[0]/G,interval[1]/g)])
            piece[p]=[dict(range=w,**ratios(w,data[p],q['width'])) for w in windows]
        print('submultiple', {p:[r['multiple'] for r in v] for p,v in piece.items()})
        branches.append(dict(scale=interval,planet=piece))
    return dict(limits=limits,history=history,branches=branches)
def problem():
    d,obs,weights=angles.data()
    d=dict(d,event=times('wide')['event'])
    return d,weights
def phase(d,w,branch,sign):
    group=branch['planet']
    factors={q['multiple'] for options in group.values() for q in options}
    assert all(group.values()) and len(factors)==1 and None not in factors
    n=next(iter(factors))
    if n==1:
        assert 35*T<branch['scale'][0]<branch['scale'][1]<37*T
        return dict(multiplier=1,standard=True)
    assert 2<=n<=6
    trio='fgh' if n%2==0 else ('efh' if n==5 and sign==1 else 'deg')
    rule=dict(zip(trio,[1,-2,1],strict=True))
    assert sum(v*angles.W[P.index(k)] for k,v in rule.items())==sum(rule.values())==0
    center=F(0);spread=F(0)
    l1=F(0);l2sq=F(0)
    for p,z in rule.items():
        i=P.index(p)
        mean,ab,norm=w[i]
        e=d['event'][i]
        l=min(F(cell[i]['az'][0])+F(cell[i]['residual'][0]) for cell in d['cells'])
        r=max(F(cell[i]['az'][1])+F(cell[i]['residual'][1]) for cell in d['cells'])
        G=gain(d,i)[1]
        lag=G*F(e['delay_model'])/150
        assert F(e['front'])>F(d['star']['position'])+F(e['sky_error'])
        center+=z*(sign*(l+r)/2+lag/2-n*mean)
        spread+=abs(z)*ab*((r-l+lag)/2+F(e['half_turns']))
        period=branch['scale'][0]/G
        l1+=abs(z)*ab/period
        l2sq+=(z*norm/period)**2
    gap=abs((center+F(1,2))%1-F(1,2))-spread
    assert gap>0
    maximum=lower(gap/l1)
    rms=sqrt_lower(gap**2/l2sq)
    print('alias',n,sign,trio,'angle gap',float(gap),'seconds',float(maximum),float(rms))
    assert maximum>3191 and rms>1225
    return dict(multiplier=n,standard=False,combination=rule,center=center,radius=spread,
             gap=lower(gap,digits),maximum_s=maximum,rms_s=rms)

def forecast(d):
    from forecast_floor import observations,project
    tr,new=observations()
    data=sorted([(x,F(300),n) for n,x,e in tr])
    fixed=times('forecast-floor')
    assert F(fixed['b_sightlines']['event']['delay_model'])<F('.0016')
    g,G=gain(d,0)
    width=F(fixed['width_s'])
    a=ceil(width*G/(37*T),digits)
    # One retained test time within 5000 s is enough to give the lower
    # bound. Use the earliest even when that one time happens to be later.
    lo,hi=coarse(d,{'b':data},a)
    lo=max(lo,lower(150*(min(new.values())-data[0][0]-5300)/F('37000.0032'),digits))
    q=regroup(d,0,[(lo,hi)],data,a)
    cases={}
    for p in q['periods']:
        test=ratios(p,data,a);k=test['multiple']
        assert k in (1,2) and k not in cases
        future={}
        for n,v in sorted(new.items()):
            options=list(kset(v-data[0][0],F(5300),a,p))
            assert options==[k*(n-data[0][2])]
            future[n]=options[0]
        left=max(lo,p[0]*g);right=min(hi,p[1]*G)
        assert left<right
        if k==1:assert 35*T<left<right<37*T
        case=dict(p=tuple(p),scale=enclose(left,right),labels=test,new=future)
        if k==2:
            w=ceil(width*right/(37*T))
            anchors=[z for z in tr if z[0] in (228,956)]
            assert len(anchors)==2
            floors={n:project(anchors,n,v,w,300)[0] for n,v in sorted(new.items())}
            assert min(floors.values())>168 and floors[2565]>785
            def rms(x,s):return sqrt_lower(sum((a-s)**2 for a in x)/(2*len(x)))
            ordered=sorted(floors.values())
            all_rms=rms(ordered,0)
            stress_rms=rms(ordered,31)
            omit=rms(ordered[:-1],0)
            omit_stress=rms(ordered[:-1],31)
            assert all_rms>269 and stress_rms>247 and omit>221 and omit_stress>199
            case.update(width=w,floors_s=floors,rms_s=all_rms,stress_s=stress_rms,omit_s=omit,omit_stress_s=omit_stress)
            print('double',float(w),'RMS',*map(float,(all_rms,stress_rms,omit,omit_stress)))
        cases[k]=case
    assert set(cases)=={1,2}
    return dict(range_seconds=(lo,hi),alpha=a,periods=q,cases=cases)

def check():
    d,w=problem()
    result=for_spitzer(d)
    for b in result['branches']:b['phase']={s:phase(d,w,b,s) for s in (-1,1)}
    assert sorted(b['phase'][1]['multiplier'] for b in result['branches'])==list(range(1,7))
    return dict(spitzer=result,forecast=forecast(d))
if __name__=='__main__':
    from common import save_or_check
    dst=HERE/'results/free-scale.json'
    if '--record' in sys.argv:assert not dst.exists()
    save_or_check(dst,check(),'--record' in sys.argv)
