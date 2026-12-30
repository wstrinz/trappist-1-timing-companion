from boot import *
import identify
from affine import *
original=identify.measurements
def dates(params):
 m,B=params
 o,_=original('wide')
 tol={k:box(B) for k in o}
 for p,n,t,w in read_input('legacy-jwst.json')['agol']:
    k=p+str(n)
    if k in ('d549','f265'):o[k]=F(t)*86400;tol[k]=box(B+m*86400*F(w))
 assert len(o)==161
 return o,tol
identify.measurements=dates
def run():
 cfg,curves=build('joint')
 ans=[]
 for m,goal,upper in [(0,'345.445014','346.678455'),(1,'341.983932','343.208391'),(3,'335.061768','336.268263')]:
    B=F(goal)
    t=Test(cfg['geometry'],curves,(m,B))
    cand=t.run()['remaining'];witness=None;sep=[]
    for q in cand:
        info,reject=enclose(t,q)
        if not info:sep.append(reject);continue
        rows=info['coefficients']
        def poly(d,kind):
            conditions={}
            for k,p in rows.items():
                b=p['tolerance'][1]+d-B+kind*p['shi']
                if kind==0:b-=p['edge']
                for l,s in [('+',1),('-',-1)]:
                    conditions[k+l]=([s,s*p['dt'],s*p['slope']],b-s*p['c'])
            return consistent(conditions)
        best=None
        for h in [0,1,3,10,30,100,300]:
            z,w=poly(B-h,1)
            if w:
                best=B-h+1/sum(w.values())
                sep.append(dict(id=q['labels'],weights=w,floor=best,trial=B-h));break
        assert best is not None
        print(m,'floor',float(min(B,best)),flush=True)
        if best>360:continue
        for margin in ['.04','.01','.001','0','-.2','-.5','-1','-2','-5']:
            z,w=poly(F(upper)-F(margin),0)
            if z is None:continue
            E,u,a1=z
            U=rnd(info['unit']+u);C=rnd(E-U*info['epoch']+t.o[t.B]);angle=rnd(info['angle']+a1/U)
            t.tol=dates((m,F(400)))[1]
            r=verify(t,q,C,U,angle)
            t.tol=dates((m,B))[1]
            if r:
                peak=400-r['margin']
                print(m,'upper',float(peak),flush=True)
                if witness is None or peak<witness['peak']:witness=dict(peak=peak,brackets=r)
                if peak<=F(upper):break
    assert witness and sep
    ans.append(dict(m=m,gate=B,sep=sep,example=witness))
    save('arc161.json',ans)
if __name__=='__main__':run()
