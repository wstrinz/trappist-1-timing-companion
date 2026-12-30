"""Certificate of the common-phase restriction. Only standard-library rational arithmetic."""
from exclude import *
from itertools import product
W=[24,15,9,6,4,3,2]
RMS_CUT=2700  # seconds
MAX_CUT=6300
DEN=10**13

def data():
    tr=normalize(read('inputs/spitzer.json')['observations'])
    obs=[(i,n,b-8000) for i,n,b,e in tr]
    assert len(tr)==157
    group=[]
    for i in range(7):
        rows=[(n,d) for p,n,d in obs if i==p]
        m=len(rows);b=sum(d for n,d in rows);c=sum(d*d for n,d in rows)
        ws=[(c-b*d)/(m*c-b*b) for n,d in rows]
        assert sum(ws)==1 and sum(w*d for w,(n,d) in zip(ws,rows))==0
        size=ceil(sqrt_lower(sum(w*w for w in ws)*len(tr),DEN)+F(1,DEN),DEN)
        group.append([sum(w*n for w,(n,d) in zip(ws,rows)),sum(map(abs,ws)),size])
    return read('results/global.json'),obs,group

def box(d,k,sign,weights):
    vals=[];limits=[];unc=[];C=[]
    for i,(b,event) in enumerate(zip(d['cells'][k],d['event'])):
        g,G=map(F,b['gain'])
        if i==0:gamma=g-W[i],G-W[i]
        assert (g-W[i],G-W[i])==gamma
        a,A=map(F,b['az'])
        r,R=map(F,b['residual'])
        # Put all linear constraints in turns. One-sided retarded arrival.
        lag=G*F(event['delay_model'])/150
        mid=sign*(a+A+r+R)/2+lag/2
        rad=(A-a+R-r+lag)/2+F(event['half_turns'])
        assert rad>0 and F(event['front'])>F(d['star']['position'])+F(event['sky_error'])
        per=lower(MINTIME*DAY/G,DEN)
        vals.append(mid);unc.append(rad);C.append(per)
        w,ab,s=weights[i]
        error=rad*ab+max(s*RMS_CUT,ab*MAX_CUT)/per
        limits.append((mid-w,error))
    # The integer origins have a Z^2 gauge. Fix k_b=0 and 0 <= k_c < 9.
    aliases=[]
    for n in range(9):
        ranges=[]
        for i in range(2,7):
            f=F(W[i]-W[1],W[0]-W[1])
            h=1-f
            center=limits[i][0]-f*limits[0][0]-h*(limits[1][0]-n)
            radius=limits[i][1]+abs(f)*limits[0][1]+abs(h)*limits[1][1]
            ranges.append(range(-((radius-center)//1), (center+radius)//1+1))
        aliases.extend([(0,n,*v) for v in product(*ranges)])
    return vals,unc,C,gamma,aliases

def vectors(obs,b,alias):
    vals,unc,per,(low,high),_=b
    a=[vals[i]-k-alias[i] for i,k,t in obs]
    R=[unc[i] for i,n,t in obs]
    C=[per[i] for i,n,t in obs]
    return a,R,C,(low,high)
def dual(obs,b,alias,v):
    # Project rounded proposed coefficients to annihilate both angle columns exactly.
    assert len(v)==len(obs) and all(type(k)==int for k in v)
    s=sum(v)
    p=sum(W[i]*k for (i,n,t),k in zip(obs,v))
    V=list(v)
    a0=next(j for j,(i,n,t) in enumerate(obs) if i==5)
    a1=next(j for j,(i,n,t) in enumerate(obs) if i==6)
    V[a0]+=2*s-p
    V[a1]+=p-3*s
    assert sum(V)==sum(W[i]*k for (i,n,t),k in zip(obs,V))==0
    a,R,C,(low,high)=vectors(obs,b,alias)
    c1=sum(W[i]*t*k for (i,n,t),k in zip(obs,V))
    c2=sum(t*k for (i,n,t),k in zip(obs,V))
    rate=min((c1+g*c2)/S for g in (low,high) for S in (MINTIME,MAXTIME))
    margin=rate+sum(k*u-abs(k)*e for k,u,e in zip(V,a,R))
    assert margin>0
    squares=sum((v/w)**2 for v,w in zip(V,C))
    cost=sum(abs(v)/w for v,w in zip(V,C))
    return sqrt_lower(margin**2/(len(obs)*squares)),lower(margin/cost)

def verify(tape,geometry=None):
    d,obs,weights=data()
    if geometry is not None:d=dict(d,event=geometry)
    count=0;result={}
    for sign in [1,-1]:
        rows=[]
        for k in range(len(d['cells'])):
            b=box(d,k,sign,weights)
            for alias in b[-1]:
                key=repr((sign,k,alias))
                r1,m1=dual(obs,b,alias,tape[key]['sse'])
                r2,m2=dual(obs,b,alias,tape[key]['max'])
                rms=min(F(RMS_CUT),max(r1,r2));maxerr=min(F(MAX_CUT),max(m1,m2))
                rows.append([rms,maxerr,k,alias])
                count+=1
        outcome=dict(rms_s=min([F(RMS_CUT)]+[q[0] for q in rows]),max_s=min([F(MAX_CUT)]+[q[1] for q in rows]),
                  aliases=len(rows),rms_worst=sorted(x[2] for x in rows if x[0]==min(y[0] for y in rows)),
                  max_worst=sorted(x[2] for x in rows if x[1]==min(y[1] for y in rows)))
        print('orientation',sign,'aliases',len(rows),'rms s',float(outcome['rms_s']),'max s',float(outcome['max_s']))
        result[sign]=outcome
    assert count==len(tape)
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--record',action='store_true')
    args=ap.parse_args()
    tape=json.loads((HERE/'results/dual.json').read_bytes())
    report=verify(tape)
    name=HERE/'results/angles.json'
    out=(json.dumps(report,default=str,sort_keys=True,indent=1)+'\n').encode()
    if args.record:name.write_bytes(out)
    assert name.read_bytes()==out
    print('Common phase certificate',sha256(out).hexdigest())
