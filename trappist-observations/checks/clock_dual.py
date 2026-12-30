"""Verify integer support multipliers for the common clock constraints."""
from linear_clock import *
def dual(rows,S,psi,s,v):
    assert len(v)==len(rows)==157 and all(type(x)==int for x in v)
    assert not sum(v) and any(v)
    def dot(j):return sum(x*r[j] for x,r in zip(v,rows,strict=True))
    # The rate is positive. Both angle and mass offsets are centered.
    c=dot(0)-abs(dot(1))*halfwidth(psi)-abs(dot(2))*halfwidth(s)
    loss=sum(abs(x)*r[3] for x,r in zip(v,rows,strict=True))
    margin=min(t*c for t in S)-dot(4)-loss
    assert margin>0
    m=sum(abs(x) for x in v)
    q=len(rows)*sum(x*x for x in v)
    return dict(rms=sqrt_lower(margin**2/q),peak=lower(margin/m),allowance=ceil(loss/m))
def choose(rows,S,psi,s,weights):
    props=[dual(rows,S,psi,s,v) for v in weights]
    return {k:max(p[k] for p in props) for k in ['rms','peak']}

def clock(geo,key,trial,record=True):
    assert key in ('rms','peak')
    assert set(trial)=={'s','S','epoch','psi'}
    q=trial['psi'];psi=F(q)
    d=problem(min(63,(F(trial['s'])+1)*32//1),geo)
    p={k:F(trial[k]) for k in ['s','S','epoch']}
    p.update(phase_angle=psi-psi//1,sigma=d['sign'])
    p.update({'k'+letter:K+psi//1 for letter,K in zip(P,d['K'],strict=True)})
    assert abs(p['s'])<=1 and 35<=p['S']<=37
    ctrl=prepare(F('.0085'))
    values=[]
    for i,n,x in geo[1]:
        date=8000+x/DAY
        v=root(ctrl,p,P[i],n,date,positive_clock=True)
        assert v['slack_turns']>0 and v['residual_s'][0]<=v['residual_s'][1]
        values.append(v)
    d2=[max(map(abs,r['residual_s'])) for r in values]
    rms=sqrt_lower(sum(t**2 for t in d2)/len(values))+F(1,10**6)
    return dict(candidate=p,rms=rms,peak=max(d2),roots=values)

