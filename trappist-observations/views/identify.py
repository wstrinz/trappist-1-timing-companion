"""Independent integer labels from ordered time stamps, continuous geometry and all sightlines.

No nearest-epoch operation, stellar mass prior, assumed turn counts or
estimated TTV corrections. Each 157+2 pair comparison is separate.
"""
from curve import *
from reorient import plus,diff,box,pt,product,div,absolute
from collections import Counter
A0='b78'
B0='b1964'
H0='h140'
def mid(x):return (x[0]+x[1])/2
def center(x):return (x[0]-mid(x),x[1]-mid(x))
def meet(x,y):
    l=max(x[0],y[0]);h=min(x[1],y[1])
    return (l,h) if l<=h else None
def integers(x):return range(-(-x[0]//1),x[1]//1+1)
def by(v,x):return product(pt(v),x)
def slice_by(I,slope,free,retain=False):
    # Necessary integer: slope*i+free = k, i in I.
    if slope==0:
        if integers(free):yield I,None
        return
    R=plus(by(slope,I),free)
    for k in integers(R):
        J=meet(I,by(1/slope,diff(pt(F(k)),free)))
        if J is not None:yield J,k if retain else None
def tests_for(name):
    regular=('wide','exact','precise')
    return regular if name=='joint' else regular+('incidental',)

def observations_later():
    # The 157 Spitzer rows and ONLY the b/h pair of GO 9256 observation
    # 012. Allow an independent 31 s shift to both later measurements.
    from comparison import data
    o,pairs=data()
    tag='jw09256-o012'
    assert pairs[tag]['b']=='b2436'
    obs=dict(o['spitzer'],b2436=o['prime']['b2436'],h178=o['incidental']['h178'])
    pair=('b2436','h178')
    assert len(obs)==159 and min(obs.values())==obs[A0] and F('8016')<obs[pair[1]]-obs[pair[0]]<8017
    for path in ('results/photometry.json','checks/measurement-win.json'):
        d=json.loads((BASE/path).read_bytes())
        for mode in ('primary','alternate'):
            for k in pair:
                v=d[tag][mode]['events'][k[0]]
                assert v['epoch']==int(k[1:]) and abs(F(v['mid'])*86400-obs[k])<31
    edge=read('edges')
    for k in pair:
        assert max(abs(F(edge[k][m]['shift_s'])) for m in ('direct','upper'))<31
    return obs,{k:box(F(331 if k in pair else 300)) for k in obs}

def measurements(which):
    if which=='incidental':return observations_later()
    data=read_input('spitzer.json')['observations']
    pair_obs=[z for z in read_input('legacy-jwst.json')['agol'] if z[0]+str(z[1]) in (B0,H0)]
    obs={p+str(n):86400*F(t) for p,n,t,u in data+pair_obs}
    assert len(obs)==159 and obs[B0]<obs[H0] and obs[A0]==min(obs.values())
    q=read('triple')['tests']['reductions']['targets_s']
    widths={p+str(n):86400*F(u) for p,n,t,u in data+pair_obs}
    tolerances={k:(-F(300),F(300)) for k in obs}
    if which=='wide':
        # Allow independent choices across all reductions, plus 300 s each.
        for k in (B0,H0):
            tolerances[k]=plus(diff(tuple(map(F,q[k])),pt(obs[k])),box(F(300)))
    elif which=='precise':
        # General three-width test with a five-minute ceiling per date.
        tolerances={k:box(min(F(300),3*w)) for k,w in widths.items()}
    elif which=='exact':
        for k,t in zip((A0,B0,H0),(F(1),F('.2'),F(1)),strict=True):
            tolerances[k]=plus(diff(tuple(map(F,q[k])),pt(obs[k])),box(t))
    else:raise ValueError(which)
    return obs,tolerances

class Test:
    def __init__(self,g,curves,which):
        self.g=g;self.f=curves;self.band=which
        self.trange=(curves['b'].low,curves['b'].high)
        assert all(self.trange==(d.low,d.high) for d in curves.values())
        self.o,self.tol=measurements(which)
        self.B,self.H=('b2436','h178') if which=='incidental' else (B0,H0)
        self.duration=self.o[self.B]-self.o[A0]
        self.unit,self.proof=self.clock()
        self.span=span(self.duration/self.unit[1],self.duration/self.unit[0])
        self.beta={k:(v-self.o[self.B])/self.duration for k,v in self.o.items()}
        self.Delta={}
        self.prel={}
        b=g['b']
        for k in self.o:
            p=g[k[0]]
            delta=plus(div(diff(self.tol[k],self.tol[self.B]),self.unit),diff(p['delay'],b['delay']))
            self.Delta[k]=delta if k!=self.B else pt(F(0))
            err=plus(diff(p['offset'],b['offset']),box(p['angle']+b['angle']))
            C=plus(pt(p['epoch']-b['epoch']),plus(err,by(p['mean'],self.Delta[k])))
            self.prel[k]=(p['mean']-b['mean'],p['mean']*self.beta[k],C)
    def clock(self):
        b=self.g['b']
        # A b event visible in front must have |angle|<.070 rad.
        # Throughout the larger cone .071 its transverse speed dominates.
        h=F('.071')
        l,u=b['rho']
        assert u<F('1.1') and l>F('.9')
        m=(b['K'][0]-u*h*V)/u-F('2e-6')
        cap=u*(h+F('.012'))+F('2e-6')
        rise=m*m-F('1.35')*cap
        assert m>0 and rise>F('.3')
        # The two b arrivals are distinct, ordered and must differ
        # by at least one full visible meridian, by monotonicity above.
        x,y='b320','b321'
        dd=self.o[y]-self.o[x]
        reserve=absolute(diff(self.tol[y],self.tol[x]))
        assert dd>reserve
        delay=b['delay'][1]-b['delay'][0]
        narrow=(1-2*b['angle']-(b['offset'][1]-b['offset'][0]))/b['mean']-delay
        extent=self.trange[1]-self.trange[0]+delay
        maximum=ceil((dd+reserve)/narrow,G)
        minimum=lower((self.duration-absolute(diff(self.tol[self.B],self.tol[A0])))/extent,G)
        assert F('5.9')<narrow and 15000<minimum<maximum<22500
        return (minimum,maximum),dict(central_slope=lower(rise,G),turn_floor=lower(narrow,G),
                   duration_cap=ceil(extent,G),short_pair=(x,y),observed_s=dd)
    def periods(self):
        # No cycle differences are supplied here. Keep all allowed
        # baseline intervals, including endpoints.
        take=[A0]+[k for k in self.o if k[0]=='b' and k not in [A0,self.B]]
        plan=[(self.span,None)];counts={}
        for k in take:
            P0,Q,Z=self.prel[k];assert P0==0 and Q!=0
            plan=[(w,-j if n is None else n) for d,n in plan
                           for w,j in slice_by(d,Q,Z,True)]
            counts[k]=len(plan)
            if not plan:break
        assert all(q>0 for d,q in plan)
        return plan,counts
    def locations(self,periods):
        candidates=[];counts={};plans=[]
        for d,n in periods:
            # b78 must be in the signed window. At every other date
            # we also require membership before testing its phase.
            tmin=self.trange[0]+d[0]-self.Delta[A0][1]
            I=meet(self.trange,(tmin,self.trange[1]))
            if I is None:continue
            plan=[(I,None)]
            for k in [self.H]+[k for k in self.o if k[0]!='b' and k!=self.H]:
                P0,Q,C=self.prel[k]
                assert P0<0
                Z=plus(C,by(Q,d))
                W=diff(self.trange,plus(by(self.beta[k],d),self.Delta[k]))
                plan=[(wt,j if w is None else w) for t,w in plan
                       if (cut:=meet(t,W)) is not None for wt,j in slice_by(cut,P0,Z,True)]
                counts[k]=counts.get(k,0)+len(plan)
                if not plan:break
            for t,i in plan:candidates.append((t,d,n,i))
            plans.append((d,n,len(plan)))
        return candidates,counts,plans
    def coefficients(self,key,T,D):
        p=self.g[key[0]];b=self.g['b'];f=self.f[key[0]]
        h=mid(T);z=mid(D)
        t0=h+self.beta[key]*z
        u=max(self.trange[0],min(self.trange[1],t0))
        # Mean angular slopes on the signed window. Include the error
        # at both arbitrary evaluation times and both minimum angles.
        dp=p['rate'];db=b['rate']
        value=f.value(u)-self.f['b'].value(h)
        err=f.err+self.f['b'].err+p['angle']+b['angle']
        intercept=plus(pt(value),box(err))
        return intercept,dp,db,plus(self.Delta[key],pt(t0-u))
    def contract(self,T,D,n,i):
        for loop in range(8):
            c,p,b,e=self.coefficients(A0,T,D)
            # n = theta_b(T)-theta_b(t_A) up to the two angle errors.
            assert self.beta[A0]==-1
            r=plus(plus(c,pt(n)),product(diff(p,b),center(T)))
            D=meet(D,plus(pt(mid(D)),plus(div(r,p),e)))
            if D is None:return
            c,p,b,e=self.coefficients(self.H,T,D)
            r=plus(diff(c,pt(i)),product(p,plus(by(self.beta[self.H],center(D)),e)))
            assert b[0]>p[1]
            T=meet(T,plus(pt(mid(T)),div(r,diff(b,p))))
            if T is None:return
        return T,D
    def label(self,k,T,D):
        if k==self.B:return [0]
        c,p,b,e=self.coefficients(k,T,D)
        r=plus(plus(c,product(diff(p,b),center(T))),product(p,plus(by(self.beta[k],center(D)),e)))
        return list(integers(r))
    def full(self,args):
        T,D,n,i=args
        pair=self.contract(T,D,n,i)
        if pair is None:return 'baseline',None
        T,D=pair
        b=self.g['b'];f=self.f['b']
        alarm=b['angle']+f.err
        z=span(f.value(T[0])-alarm,f.value(T[1])+alarm)
        labels=list(integers(plus(z,box(F(1,2)))))
        rel={}
        for k in self.o:
            r=self.label(k,T,D)
            if not r:return k,None
            rel[k]=r
        original=int(self.B[1:])
        unshifted=labels==[original] and all(v==[int(k[1:])-original] for k,v in rel.items())
        return None,dict(time=T,baseline=D,first_gap=n,later_index=i,orientations=z,labels=labels,
                         differences=rel,original=unshifted)
    def run(self):
        periods,a=self.periods()
        cand,b,entries=self.locations(periods)
        remaining=[];fail=Counter()
        for m in cand:
            where,r=self.full(m)
            if where is None:remaining.append(r)
            else:fail[where]+=1
        print(self.band,'seconds/unit',list(map(float,self.unit)),'choices',a.get(A0),len(periods),
              b.get(self.H),len(cand),len(remaining),'failures',dict(fail),flush=True)
        for q in remaining[:10]:print('b integer',q['labels'],'original',q['original'],'t',list(map(float,q['time'])),
                                   'b counts',q['first_gap'],'h index',q['later_index'])
        return dict(unit=self.unit,clock=self.proof,counts=a,locations=b,spans=entries,
                    coarse=cand,rejected=fail,remaining=remaining)
def solve(name,verified=True):
    cfg,curves=build(name,verified)
    trials={k:Test(cfg['geometry'],curves,k).run() for k in tests_for(name)}
    return dict(name=name,phase=cfg,tests=trials)
if __name__=='__main__':
    name=sys.argv[1]
    path=BASE/'results'/('identify-'+name+'.json')
    record='--record' in sys.argv
    if record:assert not path.exists()
    scan='--scan' in sys.argv
    q=solve(name,not scan)
    if not scan:save_or_check(path,q,record)
