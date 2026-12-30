"""Scoring stage only. Reads frozen predictions, never calls any fitting routines."""
from pathlib import Path
from fractions import Fraction as F
import csv,io,json,statistics,math,sys
from hashlib import sha256
from photometry.lock import check
B=Path(__file__).resolve().parent
D=B/'results'
day=86400
def load(p):return json.loads((B/p).read_bytes())
def key(p,n):return p+str(n)
def rms(r):return math.sqrt(statistics.mean(float(x)**2 for x in r))
def summary(v):
    v=list(v)
    if not v:return None
    return dict(n=len(v),rms_s=rms(v),median_absolute_s=statistics.median(map(abs,v)),
        mean_s=statistics.mean(v),max_abs_s=max(map(abs,v)))
def events():
    groups={}
    def use(g,rows):
        groups[g]={key(p,n):float(F(t)) for p,n,t,*_ in rows}
    use('spitzer',load('inputs/spitzer.json')['observations'])
    old=load('inputs/legacy-jwst.json')
    use('jwst23',old['agol']);use('jwst11',old['other'])
    use('ground',load('refs/sealed-southworth.json'))
    links=load('inputs/index.json')
    photo=load('results/photometry.json')
    for subset,method,which in [('prime','primary','prime'),('incidental','primary','incidental'),('alternate','alternate','prime')]:
        vals=[]
        for p,n,tag in links[which]:
            obj=photo[tag][method]['events'].get(p)
            if obj is None:
                assert subset=='incidental'
                continue
            assert obj['epoch']==n
            vals.append([p,n,obj['mid']])
        use(subset,vals)
    assert [len(groups[g]) for g in ['prime','ground','alternate']]==[22,8,22]
    for p in 'be':
        groups[p]={k:t for k,t in groups['prime'].items() if k[0]==p}
    pairs={}
    for p,n,tag in links['prime']:pairs.setdefault(tag,{})[p]=key(p,n)
    assert len(pairs)==11 and all(set(d)==set('be') for d in pairs.values())
    return groups,pairs,photo
def paired(d,pairs):
    return {k:d[pos['e']]-d[pos['b']] for k,pos in pairs.items()}
def predictions():
    results={}
    for p in sorted((B/'forecasts').glob('*.json')):
        d=load(p)
        results[p.stem]={key(q,n):t for g,q,n,t in d['dates']}
    return results
def diff(before,after):
    s=sum(b*b-a*a for b,a in zip(before,after))
    coeff=2*sum(abs(b-a) for b,a in zip(before,after))
    return dict(wins=sum(abs(b)>abs(a) for b,a in zip(before,after)),
            change_rms_s=rms(before)-rms(after),uniform_time_margin_s=s/coeff if coeff>0 else None)
def result():
    groups,pairs,photo=events()
    methods=predictions()
    old=load('inputs/legacy-jwst.json')
    gap={k:float(F(v)) for k,v in old['gap_reductions'].items()}
    table={};rows=[];photo_rows=[]
    for visit,v in sorted(photo.items()):
        for p,e in v['primary']['events'].items():
            t=e['mid'];shift=e['primary_minus_alt_s']
            photo_rows.append([visit,p,e['epoch'],f'{t:.10f}',f'{e["scatter_s"]:.3f}',
                 f'{shift:.3f}' if shift is not None else '',f'{e["depth_ppt"]:.3f}',
                 f'{e["chord_minutes"]:.3f}',f'{e["edge_rms_ppt"]:.4f}',', '.join(e['flags'])])
    diffs={}
    for name,t in methods.items():
        errors={k:{i:(t[i]-m)*day for i,m in group.items()} for k,group in groups.items()}
        for g in ('prime','alternate'):
            gaperrors=paired(errors[g],pairs)
            errors['gap' if g=='prime' else 'gap_alt']=gaperrors
        diffs[name]=errors
        lag=day*(t['h140']-t['b1964'])
        s={k:summary(d.values()) for k,d in errors.items()}
        s['h_minus_b_s']=lag
        s['h_minus_b_error_s']={ref:lag-v for ref,v in gap.items()}
        table[name]=s
    for g in ('spitzer','jwst23','jwst11','ground','prime','gap','incidental','alternate','gap_alt'):
        if g in groups:observed=groups[g]
        else:observed=paired(groups['prime' if g=='gap' else 'alternate'],pairs)
        for i,v in observed.items():
            rows.append([g,i,f'{v:.11f}',*[f'{diffs[name][g][i]:.5f}' for name in methods]])
    for name,s in sorted(table.items(),key=lambda row:row[1]['prime']['rms_s']):
        s['against']={k:{g:diff(list(diffs[k][g].values()),list(diffs[name][g].values()))
                       for g in ('prime','gap','ground')} for k in ('reverse','linear','agol','agol-light')}
        print(f'{name:13}',*[f'{s[g]["rms_s"]:10.2f}' for g in ('spitzer','jwst23','jwst11','ground','prime','b','e','gap','alternate')],
              f'{s["h_minus_b_s"]:11.2f}',flush=True)
    return table,[['set','event_or_visit','observed_days',*[n+'_minus_obs_s' for n in methods]],*rows],[
        ['visit','planet','epoch','bjd_tdb_minus_2450000','block_s','primary_minus_alternate_s','central_depth_ppt','chord_minutes','edge_rms_ppt','flags'],*photo_rows]
def output(record=False):
    check()
    print('Model, RMS seconds Spitzer JWST23 JWST11 Ground Prime b e Gap Alternate, signed h minus b s')
    table,rows,photo=result()
    def text_csv(content):
        buf=io.StringIO(newline='')
        csv.writer(buf,lineterminator='\n').writerows(content)
        return buf.getvalue()
    for path,blob in [('scores.json',json.dumps(table,allow_nan=False,sort_keys=True,indent=1)+'\n'),
                      ('residuals.csv',text_csv(rows)),('midpoints.csv',text_csv(photo))]:
        p=D/path
        if record:p.write_bytes(blob.encode())
        assert p.read_bytes()==blob.encode()
        print(path,sha256(blob.encode()).hexdigest())
if __name__=='__main__':output('--record' in sys.argv)
