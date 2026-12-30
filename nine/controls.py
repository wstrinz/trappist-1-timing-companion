import nine as n
from nine import F,ROOT,save,chart,propose,halfway,Surface,aa,json,sys
def run():
 qs=n.init()
 check='--check' in sys.argv
 old=json.loads((ROOT/'controls.json').read_bytes()) if check else None
 data={}
 for j,key in enumerate(aa.keys):
    if not check:
        q=dict(qs[2],psi=(F('-53.381'),F('-53.331')),s=(F('.10'),F('.26')),clock=(F('3122000'),F('3125000')))
        for step in range(4):
            ep,r,b,c,val=propose(q,chart(q),False,0,j)
            R=halfway(q['clock'])+r
            psi=halfway(q['psi'])+b/R
            s=halfway(q['s'])+c/R
            def clean(x):return F(round(x*10**14),10**14)
            def around(x,d,cap=None):
                return (clean(x-d),clean(x+d)) if not cap else (max(-1,clean(x-d)),min(1,clean(x+d)))
            q=dict(q,psi=around(psi,F('.01')),s=around(s,F('.075'),1),clock=around(R,500))
        trial=dict(psi=str(clean(psi)),s=str(clean(s)),S=str(clean(R/86400)),epoch=str(clean(8000+ep/86400)))
    else:trial=old[key]['trial']
    s=F(trial['s']);assert -1<=s<=1
    eng=Surface((s,s),n.geo)
    roots={k:eng.precise(qs[2],trial,(i,l,t)) for k,(i,l,t,_) in zip(aa.keys,n.obs) if k!=key}
    m=max(abs(x) for a in roots.values() for x in a['residual_s'])
    data[key]=dict(trial=trial,upper=m,roots=roots)
    print(key,float(m),flush=True)
 if check:assert json.loads(json.dumps(data,default=str))==old
 else:save('controls.json',data)
if __name__=='__main__':run()
