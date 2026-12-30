"""Standard-library audit. Fail closed on a missing checkpoint or inconsistent gate."""
from pathlib import Path
import os,csv,hashlib,statistics as st,json,gzip,math
os.chdir(Path(__file__).resolve().parent)
assert __debug__
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
p=json.load(open('results/progress.json'))
# Historical protocol text is external. Its recorded digest is a premise.
assert p['pins'].pop('PROTOCOL.md')=='03b4ce352747a5936f2b162cab9b41b07baafe298b82074933c7558f7bb0fa03'
for k,h in p['pins'].items():assert sha(k)==h
med=st.median
rows=[];allrows=[]
for j in range(28):
 rec=p['cells'][str(j)];k=f'results/{j:02}.json.gz'
 assert sha(k)==rec['hash']
 c=json.load(gzip.open(k));t=c['truth']
 assert c['seed']==[15304,j//4,j//2%2,j%2] and c['comparison_ppm']<=1
 x=c['contacts'][0];a=c['fits'];assert len(a)==4 and all(len(z)==64 for z in a)
 def pair(l,r):return math.inf if l['edge'] or r['edge'] else abs(l['mid']-r['mid'])
 for i,f in enumerate(a):
    for w in f:
        assert w['mid']-t==w['error']
        assert w['mid']==min(w['modes'])[1]
        assert w['span']==w['sets'][-1][1]-w['sets'][0][0]
        assert w['contains']==any(l<=t<=h for l,h in w['sets'])
        assert w['edge'] or .5<w['depth']<1.5
    ok=[w for w in f if not w['edge']]
    errors=[v['error'] for v in ok]
    H=sum(abs(z)<=300 for z in errors)
    cov=sum(v['contains'] and v['span']<=600 for v in ok)
    shifts=[med([pair(l,r) for l,r in zip(f,u)]) for u in a[1:]]
    val=med(errors) if len(ok)==64 else None
    valid=len(ok)==64 and abs(val)<=60 and H>=61 and cov>=58 and max(shifts)<=120
    narrow=[v for v in ok if v['span']<=600]
    data=dict(cell=j,visit=x['visit'],scenario=x['scenario'],ramp=j//2%2,noise='WC'[j%2],fit=['PQ','PE','KQ','KE'][i],
        med_s=val,edge=64-len(ok),within300=H,contains=sum(v['contains'] for v in ok),short_contains=cov,
        abstain=64-len(narrow),false_exclusion=sum(not v['contains'] for v in narrow),
        split=sum(len(v['sets'])>1 for v in ok),timing_rms_s=math.sqrt(st.mean(v*v for v in errors)) if ok else None,
        span_median_s=med([v['span'] for v in ok]) if ok else None,gl_ppm=c['comparison_ppm'])
    if not i:
        assert valid==rec['accepted'] and H==rec['hits'] and cov==rec['coverage'] and val==rec['median']
        assert [v if math.isfinite(v) else None for v in shifts]==rec['shifts']
        data.update(PE=shifts[0],KQ=shifts[1],KE=shifts[2],passed=valid)
        rows.append(data)
    allrows.append(data)
for key in ['Garcia','Gressier','joint','pilot']:
 for v in ['74','58']:
    a=[x for x in rows if x['visit']==v and x['scenario']==key]
    if a:print(v,key,[sum(z[k] for z in a) for k in ['passed','within300','contains','short_contains','abstain','false_exclusion','edge']])
for v in ['74','58']:
 a=[x for x in rows if x['visit']==v]
 print(v,len(a),[sum(z[k] for z in a) for k in ['passed','within300','contains','short_contains','abstain','false_exclusion','edge']])
print('max integration',max(x['gl_ppm'] for x in rows))
with open('cells.csv','w',newline='') as f:
 w=csv.DictWriter(f,allrows[0].keys());w.writeheader();w.writerows(allrows)
