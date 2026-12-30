"""Replay the same signed transports with time-varying error bounds.

This arithmetic only uses the running high-water trace, maximum local
defects and geometry records. The basic ledger retains an independent test
of its uniform-radius inequality.
"""
from verify import *
D=10**42    # length and increment units
K=10**6     # Gramian trace units
def ceilint(x):return int(-((-x)//1))

def prepare(path):
    h,tail,events=read_stream(path)
    simple=transfer(tail,step=h)
    count=0;blocks=[]
    for line in path.read_text().splitlines():
        if not line.startswith('G '):continue
        j,high,_,_,ma,mb,*_=map(F,line.split()[1:])
        assert j.denominator==1 and count<j<=count+1000
        # The native file reports running maxima, so each row bounds every
        # transition ending in this group, including its first one.
        blocks.append((int(j)-count,ceilint(up17(high)*K),ceilint(up17(ma)*D),ceilint(up17(mb)*D)))
        count=int(j)
    assert count==simple['steps']
    return h,simple,blocks

def carry(blocks,h,ri,detail=False):
    assert 0<ri<=F('1e-10')
    cost=18 if abs(h)==F(1,4) else 3
    Z=223 if cost==18 else 152
    limit=D//10**10
    # U / D^2 bounds ||v0 / 256||^2 plus the sum of squared defects.
    U=ceilint((ri*D/256)**2)
    j=0;check=[]
    for steps,G,a0,b0 in blocks:
        v=isqrt(G*U//K)+1
        for _ in range(steps):
            if v>limit:return None
            # v/D bounds the current entry displacement. Charge the next
            # innovation before using the trace to bound the next node.
            r=a0+(v*(b0+cost*v)+D-1)//D
            U+=r*r
            v=isqrt(G*U//K)+1
        assert K*v*v>G*U
        # v is nondecreasing inside each block, including the change of
        # trace at its entrance. Check the continuous bound at this maximum.
        maxr=a0+(v*(b0+cost*v)+D-1)//D
        if v>limit or Z*v+100*maxr>=200*limit:return None
        j+=steps
        if detail:check.append([j,U,v,maxr])
    return dict(steps=j,initial=ri,knots=F(v,D),continuous=F(Z*v+100*maxr,100*D),record=check)

def feasible(h,simple,blocks):
    # This search for a short decimal witness has no role in read-only replay.
    a0=simple['initial'];unit=F(1)
    while a0<unit*10000:unit/=10
    lo=int(a0//unit)
    assert carry(blocks,h,unit*lo) is not None
    hi=min(ceilint(F('1e-10')/unit),lo*2)
    while unit*hi<F('1e-10') and carry(blocks,h,unit*hi) is not None:
        lo=hi;hi=min(2*hi,ceilint(F('1e-10')/unit))
    while hi-lo>1:
        mid=(hi+lo)//2
        if carry(blocks,h,unit*mid) is None:hi=mid
        else:lo=mid
    return max(a0,unit*lo)

def check(name,witness=None):
    trial='ray' if name=='pilot' else name
    x,origin,unit=input42(False,trial)
    caps(x)
    if name=='pilot':
        paths={'pilot':HERE/'ray-1280.txt'}
        old=None
    else:
        paths={k:HERE/(name+'-v2-'+k+'.txt') for k in ('back','forward')}
        old=json.loads((BASE/'results'/(name+'-ivp.json')).read_bytes())
    out={}
    for k,p in paths.items():
        digest=sha256(p.read_bytes()).hexdigest()
        if old:assert digest==old['chronology'][k]['sha256']
        else:assert digest=='2c51d721a6ba13d39a2f117a38385f5a9fe7bfcc2e35d45d3a2371154b40ec13'
        h,simple,blocks=prepare(p)
        assert h*simple['steps']==dict(pilot=160,back=-2400,forward=13600)[k]
        ri=feasible(h,simple,blocks) if witness is None else F(witness['arcs'][k]['initial'])
        result=carry(blocks,h,ri,True)
        assert result is not None and result['continuous']<F('2e-10')
        assert ri>=simple['initial'] and ri<=F('1e-10')
        assert carry(blocks,h,F('1e-10')) is None
        result.update(digest=digest,uniform=simple['initial'],unit_h=h)
        out[k]=result
        print(trial,k,'knot bound',float(result['knots']),'continuous',float(result['continuous']),
              'old',float(simple['initial']),'now',float(ri),flush=True)
    first=min(x['initial'] for x in out.values())
    coarse=min(x['uniform'] for x in out.values())
    if old:assert coarse==F(old['initial'])
    v=a(LAM).sqrt()*299792458
    length=v*a(unit*86400)
    assert first<=F('1e-10') and first>=coarse
    return dict(arcs=out,initial=first,uniform=coarse,factor=down(first/coarse,10**6),
        position_m=pair(length*a(first),10**15),proxy_m_s=pair(v*a(first),10**21),
        time_unit_s=unit*86400,state_grid=D,trace_grid=K)

if __name__=='__main__':
    name=sys.argv[1]
    assert name in ('pilot','ray','jac','compact')
    path=BASE/'results'/('bands-'+name+'.json')
    write='--record' in sys.argv
    supplied=None if write else json.loads(path.read_bytes())
    save_or_check(path,check(name,supplied),write)

