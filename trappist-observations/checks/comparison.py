"""Integer and rational scoring of date boxes and measurement perturbations."""
from pathlib import Path
from fractions import Fraction as F
import statistics,sys,json
from hashlib import sha256
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from exclude import lower,ceil,sqrt_lower
import score as sc
from refs.tables import parse,linear
B=sc.B
SEC=86400
names={'ray':'ray-fixed','jac':'jacobi','compact':'orbits14'}
pinned={'photometry.json':'aa953b5eef75fda36b27781fc2175ac70959ded3d50aeaf0655832bec472ec99',
        'scores.json':'5b95328a77dfe7c9071b35dcec6da49d0f0fe11cb805cc3a6c4aa371e7607483',
        'go1981.json':'886a6acab4637e94aa13b81ca3ec0c2fd6cda6653e6bb4af68eece564d6529d1',
        'edges.json':'fff0fe778e6cecadb421e722d8ec5212df2a76a53b90a16c11c52491a87ced0c'}
def pair(a,b=None):
    if b is None:b=a
    assert a<=b
    return lower(a),ceil(b)
def minus(x,y):
    return x[0]-y[1],x[1]-y[0]
def modulus(x):
    assert x[0]<=x[1]
    return (min(map(abs,x)) if x[0]*x[1]>0 else F(0)),max(map(abs,x))
def norm(values):
    assert len(values)>0
    x,y=zip(*(modulus(v) for v in values))
    def rms(r):
        return sqrt_lower(sum(a*a for a in r)/len(r))
    return dict(n=len(values),rms_s=pair(rms(x),rms(y)+F('1e-6')),
        median_abs_s=pair(statistics.median(x),statistics.median(y)),max_s=pair(max(x),max(y)))
def advantage(before,after):
    assert before.keys()==after.keys()
    # Lower bound for sum (p-y-e)^2 - (q-y-e)^2 with independent
    # perturbations |e| <= d. The quadratic e terms cancel identically.
    margin=F(0);variation=F(0);wins=0
    for i,x in before.items():
        y=after[i]
        b,a=modulus(x)[0],modulus(y)[1]
        margin+=b*b-a*a
        variation+=2*modulus(minus(x,y))[1]
        wins+=int(b>a)
    assert variation>0
    return dict(strict_wins=wins,sse_difference_floor=lower(margin),
        margin_s=lower(margin/variation) if margin>0 else None)

def data():
    sc.check()
    for f,h in pinned.items():assert sha256((B/'results'/f).read_bytes()).hexdigest()==h
    old=sc.load('inputs/legacy-jwst.json')
    nums=sc.load('inputs/spitzer.json')['observations']
    def group(rows):return {p+str(n):F(t)*SEC for p,n,t,*_ in rows}
    obs={'spitzer':group(nums),'jwst23':group(old['agol']),'jwst11':group(old['other']),
         'ground':group(sc.load('refs/sealed-southworth.json'))}
    index=sc.load('inputs/index.json')
    pairs={}
    photo=sc.load('results/photometry.json')
    for g,method,lst in [('prime','primary','prime'),('alternate','alternate','prime'),('incidental','primary','incidental')]:
        obs[g]={}
        for p,n,tag in index[lst]:
            key=p+str(n)
            event=photo[tag][method]['events'][p]
            assert event['epoch']==n
            obs[g][key]=F(event['mid'])*SEC
            if g=='prime':pairs.setdefault(tag,{})[p]=key
    assert len(set.union(*(set(g) for g in obs.values())))==225
    assert len(pairs)==11 and len(obs['prime'])==len(obs['alternate'])==22
    for p in 'be':obs[p]={k:t for k,t in obs['prime'].items() if k[0]==p}
    controls=set([tag for tag in index['controls']])
    assert not controls & set(pairs)
    return obs,pairs
def exact_predictions(name):
    rows=sc.load('forecasts/'+name+'.json')['dates']
    if name=='linear':
        tr=parse(sc.load('inputs/spitzer.json')['observations'])
        d={p:linear(tr,p) for p in 'bcdefgh'}
        y={}
        for g,p,n,t in rows:
            stamp=(d[p][0]+n*d[p][1])*SEC
            assert abs(stamp-F(t)*SEC)<F('1e-4')
            y[p+str(n)]=(stamp,stamp)
        return y
    return {p+str(n):(F(t)*SEC,)*2 for g,p,n,t in rows}
def epochs(date):return tuple(F(t)*SEC for t in date)
def rpo(name,scope='wide-',kind='central'):
    rows=sc.load('results/'+scope+'roots.json')[kind]['set'][name]['rows']
    return {r['planet']+str(r['epoch']):epochs(r['bjd_minus_2450000']) for r in rows}
def ivp(name,kind):
    rows=sc.load('results/'+name+'-'+kind+'.json')['samples']
    return {k:epochs(r['date']) for k,r in rows.items()}
def errors(obs,pairs,t):
    assert len(t)==225
    err={g:{i:minus(t[i],(z,z)) for i,z in group.items()} for g,group in obs.items()}
    for g,j in [('prime','gap'),('alternate','gap_alt')]:
        err[j]={tag:minus(err[g][p['e']],err[g][p['b']]) for tag,p in pairs.items()}
    return err
def gaps(t,obs):
    old=sc.load('inputs/legacy-jwst.json')['gap_reductions']
    sig={k:F(v) for k,v in old.items()}
    sig.update({'pipeline_'+k:F(z) for k,z in sc.load('results/go1981.json')['signed_seconds'].items()})
    g=minus(t['h140'],t['b1964'])
    late=minus(t['h178'],t['b2436'])
    val=obs['incidental']['h178']-obs['prime']['b2436']
    return dict(h_minus_b=pair(*g),residuals_s={k:pair(g[0]-m,g[1]-m) for k,m in sig.items()},
        later_h_minus_b=pair(*late),later_residual_s=pair(late[0]-val,late[1]-val))
def proof(obs,pairs,t,method,controls):
    err=errors(obs,pairs,t)
    result={g:norm(list(d.values())) for g,d in err.items()}
    against={label:{g:advantage(ref[g],err[g]) for g in ('prime','gap','ground','alternate')}
             for label,ref in controls.items() if label!=method}
    raw=exact_predictions(method)
    devi=max(modulus(minus(q,raw[k]))[1] for k,q in t.items())
    misses=[k for k,q in t.items() if not q[0]<=raw[k][0]<=q[1]]
    return dict(bounds=result,gaps=gaps(t,obs),against=against,maximum_numerical_error_s=ceil(devi),
        outside_saved_boxes=misses)
def join(obs,pairs):
    # Numerically recorded arrays here are fixed comparators, without an
    # interval proof of their respective dynamics. Linear is rational.
    controls={n:errors(obs,pairs,exact_predictions(n)) for n in ['linear','agol','agol-light']}
    refreshed=sc.load('results/reference24.json')['scores']
    base=exact_predictions('agol')
    for g in ['prime','ground']:
        for key,row in refreshed[g]['rows'].items():base[key]=(SEC*F(row['bjd_minus_2450000']),)*2
    controls['2024']=errors(obs,pairs,base)
    controls['reverse']=errors(obs,pairs,rpo('reverse'))
    controls['reverse-expanded']=errors(obs,pairs,rpo('reverse',kind='expanded'))
    return controls
def check(name):
    obs,pairs=data()
    controls=join(obs,pairs)
    if name=='repeat':
        output={}
        for i in ['forward','reverse']:
            output[i]={}
            for scope,group in [('','inner'),('wide-','wide')]:
                for kind in ['central','expanded']:
                    report=proof(obs,pairs,rpo(i,scope,kind),i,controls)
                    assert not report['outside_saved_boxes']
                    output[i][group+'-'+kind]=report
            print(i,'wide primary RMS',*[float(z) for z in output[i]['wide-central']['bounds']['prime']['rms_s']])
        return output
    records={}
    for kind in ['ivp','tilted']:
        t=ivp(name,kind)
        report=proof(obs,pairs,t,names[name],controls)
        if kind=='ivp':assert report['maximum_numerical_error_s']<F('.05')
        print(names[name],kind,'training max',list(map(float,report['bounds']['spitzer']['max_s'])),
            'prime RMS',list(map(float,report['bounds']['prime']['rms_s'])),
            'outside',len(report['outside_saved_boxes']),'max numerical error',float(report['maximum_numerical_error_s']))
        for ref in ['reverse','linear']:
            for g in ['prime','gap','ground']:
                assert report['against'][ref][g]['sse_difference_floor']>0
        records[kind]=report
    return records
if __name__=='__main__':
    name=sys.argv[1]
    if not __debug__:raise RuntimeError('Enable assertions')
    assert name in [*names,'repeat']
    data_out=check(name)
    path=B/'results'/('comparison-'+name+'.json')
    b=(json.dumps(data_out,sort_keys=True,indent=1,default=str)+'\n').encode()
    if '--record' in sys.argv:path.write_bytes(b)
    assert path.read_bytes()==b
    print(path.name,sha256(b).hexdigest())

