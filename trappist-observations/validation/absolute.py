"""Compare inertial time solutions against the continuous date records.

The solver does not read observations, forecasts or reduced-field streams.
Only the body and integer cycle pairs are used in its event roster.
"""
from verify import *
from exclude import ceil,lower
PIN['labels.json']='8c52400a9eea495fcc5ef527cbaf1724fd417bb5db4754cf3ddeb7679a73ebf5'
SEC=86400
def model(name,write=False):
    events=[(P.index(p),n) for group,p,n in read_input('labels.json')]
    assert len(set(events))==len(events)==225
    modes=2;back=2400;end=13600
    az=F(0)
    if name in ('forward','reverse'):
        sign=1 if name=='forward' else -1
        y=COE[0][:28]
        planets=[v*(sign if (j<14 and j%2 or j>=14 and not j%2) else 1) for j,v in enumerate(y)]
        geo=read_input('geometry.json')[name]
        S,ph,az=map(F,geo['params'])
        t0=8000-S*ph
        unit=S/COE[0][-2]
        def origin(j):
            w=sign*A.atan2(a(y[2*j+1]),a(y[2*j]))/(2*A.pi())-a(az)
            n=int(w.floor().unique_fmpz())
            assert n<w+ball('1e-8')<n+1
            return 1+n-geo['shifts'][j]
        first=[origin(i) for i in range(7)]
    else:
        if name in ('profile','widths'):
            f=BASE/name/'state.txt'
            s=json.loads((BASE/'results'/('profile.json' if name=='profile' else 'widths-input.json')).read_bytes())
            assert s['input_sha256']==sha256(f.read_bytes()).hexdigest()
            x=list(map(F,f.read_text().split()))
            t0,unit=F(s['t0']),F(s['unit'])
            modes=4 if name=='profile' else 2
            end=10000
            events=[(P.index(p),n) for p,n,*_ in read_input('spitzer.json')['observations']]+[(0,1964),(6,140)]
            assert len(events)==159
        else:x,t0,unit=input42(False,'ray' if name=='pilot' else name)
        first=winding(x)
        assert all(t==0 for t in x[2::3])
        planets=[t for i,t in enumerate(x) if i%3!=2]
        if name=='pilot':
            back=0;end=160
            counts=(25,16,10,6,4,3,3)
            events=[(i,first[i]+j) for i,c in enumerate(counts) for j in range(c)]
    assert len(planets)==28
    data=[[name,back,end,modes],[LAM,az],MASSES,first,planets,*sorted(events)]
    buf=''.join(' '.join(map(str,r))+'\n' for r in data).encode('ascii')
    f=HERE/('absolute-'+name+'.in')
    if write:
        with f.open('xb') as out:out.write(buf)
    assert f.read_bytes()==buf
    return dict(input=sha256(buf).hexdigest(),epoch=t0,unit=unit,events=set(events),modes=modes)

def references(name):
    def report(p):return json.loads((BASE/'results'/(p+'.json')).read_bytes())
    if name in ('forward','reverse'):
        q=report('wide-roots')['central']['set'][name]['rows']
        rows={r['planet']+str(r['epoch']):r['bjd_minus_2450000'] for r in q}
        return [rows,rows]
    if name=='pilot':
        x,t0,unit=input42()
        import tilted
        q,rows=chronology(HERE/'ray-1280.txt',x,t0,unit)
        all_rows={k:r['date'] for k,(b,r) in rows.items()}
        first=winding(x);star=observer();cap=tilted.tilted(star)
        h,_,r=read_stream(HERE/'ray-1280.txt')
        tilted_rows={P[i]+str(first[i]+n):tilted.root(h,k,tau,x,v,star,t0,unit,cap)['date']
                     for i,n,k,tau,x,v,*_ in r}
        return [all_rows,tilted_rows]
    if name=='profile':
        q=report('witness')
        z=[q['edge']['rows'],q['tilt']['rows']]+[report('interior')['full']['rows']]*2
    elif name=='widths':
        q=report(name)
        z=[q['edge']['rows'],q['tilt']['rows']]
    else:z=[report(name+'-'+k)['samples'] for k in ('ivp','tilted')]
    return [{k:r['date'] for k,r in d.items()} for d in z]

def test(name,path,smoke=False):
    cfg=model(name)
    cases=cfg['modes'];wanted=cfg['events']
    rows=path.read_bytes().decode('ascii').splitlines()
    head=rows.pop(0).split()
    assert rows.pop()=='complete' and len(rows)==len(wanted)*cases
    assert head[:2]==['A1',name] and F(head[2]) in (F('.125'),F('.25'))
    assert int(head[3])==cases and int(head[4])==len(wanted) and int(head[5])>=64
    grouped=[{} for i in range(cases)]
    for row in rows:
        i,n,mode,*items=row.split()
        i,n,mode=map(int,(i,n,mode))
        key=P[i]+str(n)
        assert (i,n) in wanted and 0<=mode<cases and key not in grouped[mode]
        meridian,root,delay,leg,front,impact,slope,res,ret=map(F,items)
        assert abs(root)<F('.02') and -F('.002')<leg<0 and -F('.002')<delay<0
        assert front>F('.85') and 0<=impact<F('.048') and slope>F('.02')
        assert abs(res)<F('1e-14') and abs(ret)<F('1e-17')
        tick=cfg['unit']*SEC
        date=cfg['epoch']*SEC+(meridian+root+delay)*tick
        grouped[mode][key]=dict(clock_s=date,meridian=meridian,move_s=tick*root,delay_s=tick*delay,
           star_leg_s=tick*leg,front=front,impact=impact,slope=slope,res=abs(res),ret=abs(ret))
    print(name,'numerical rows',len(rows),'sightlines',cases)
    if smoke:return
    records=references(name)
    outcome=[]
    for mode,(times,ref) in enumerate(zip(grouped,records,strict=True)):
        assert times.keys()==ref.keys()
        shifts=[];clear=[];outside=[]
        for k,x in times.items():
            l,u=[F(z)*SEC for z in ref[k]]
            y=x['clock_s']
            shifts.append(abs(y-(u+l)/2));clear.append(min(y-l,u-y))
            if not l<=y<=u:outside.append(k)
        out=dict(events=len(ref),closest_margin_s=lower(min(clear),10**10),
                 max_center_shift_s=ceil(max(shifts),10**10),outside=sorted(outside),
                 front=lower(min(x['front'] for x in times.values())),
                 max_impact=ceil(max(x['impact'] for x in times.values()),10**12),
                 slope=lower(min(x['slope'] for x in times.values())),
                 max_stationarity=up(max(x['res'] for x in times.values()),10**24),
                 max_light_residual=up(max(x['ret'] for x in times.values()),10**24))
        if name!='pilot':
            b,h=[times[k] for k in ['b1964','h140']]
            out.update(b=b,h=h,lag=h['clock_s']-b['clock_s'],
                       retarded_shift_s=h['move_s']-b['move_s'],
                       delay_difference_s=h['delay_s']-b['delay_s'])
        print('mode',mode,'max center shift s',float(max(shifts)),'min slack',float(min(clear)),'outside',len(outside))
        outcome.append(out)
    result=dict(name=name,input=cfg['input'],source=sha256((HERE/'absolute.cpp').read_bytes()).hexdigest(),
                stream=sha256(path.read_bytes()).hexdigest(),step=head[2],mantissa=int(head[5]),results=outcome)
    if name in ('profile','widths','jac','ray','compact'):
        tight=json.loads((BASE/'results'/('sight-'+name+'.json')).read_bytes())
        slack=[]
        assert len(tight['rows'])==len(wanted)
        for key,row in tight['rows'].items():
            l,h=[F(t)*SEC for t in row['date']]
            for j in (0,1):
                y=grouped[j][key]['clock_s']
                slack.append(min(y-l,h-y))
        assert min(slack)>0
        result['inclined']=dict(count=len(slack),slack_s=lower(min(slack),10**10))
    if name=='profile':
        # Equal-inclination azimuths on opposite faces. The secant must
        # lie inside the whole-domain derivative enclosure by the MVT.
        z=json.loads((BASE/'results/triple.json').read_bytes())
        bound=z['coefficients']
        A0=F('.0004')
        assert A0<F(z['azimuth']) and F(z['tilt'])>=F('.006') and cases==4
        assert set(grouped[0])==set(bound)
        slack={};linear=[];angle=[0,0,-A0,A0]
        for k,row in bound.items():
            lo,hi=map(F,row['sec_per_rad'])
            slope=(grouped[3][k]['clock_s']-grouped[2][k]['clock_s'])/(2*A0)
            slack[k]=lower(min(slope-lo,hi-slope))
            for times,psi in zip(grouped,angle,strict=True):
                v=times[k]['clock_s']-cfg['epoch']*SEC-F(row['c'])-psi*F(row['d'])
                linear.append(F(row['e'])-abs(v))
        assert min(slack.values())>0 and min(linear)>0
        result['azimuth']=dict(angles=angle,secants=len(slack),value_tests=len(linear),
            min_s_per_rad=min(slack.values()),min_affine_slack_s=lower(min(linear)))
        print('Independent inertial secants and affine bounds',result['azimuth'])
    return result
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('name',choices=['pilot','ray','jac','compact','forward','reverse','profile','widths'])
    ap.add_argument('--input',action='store_true')
    ap.add_argument('--record',action='store_true')
    ap.add_argument('--smoke',action='store_true')
    ap.add_argument('--compare',type=Path)
    p=ap.parse_args()
    if p.input:
        print(p.name,model(p.name,True)['input'])
    else:
        path=HERE/('absolute-'+p.name+'.txt')
        r=test(p.name,p.compare or path,p.smoke)
        if not p.smoke:
            if p.compare:
                assert not p.record and all(not q['outside'] for q in r['results'])
            else:
                assert all(not q['outside'] for q in r['results'])
                save_or_check(BASE/'results'/('absolute-'+p.name+'.json'),r,p.record)
