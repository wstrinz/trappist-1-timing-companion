"""Reintegrate every panel of E36. Validated dense Taylor extensions of the signed Picard steps."""
from common import *
import gzip,argparse
SCALE=2**60
# Each signed leg starts afresh at an enclosed knot. Use the next turn's
# entrance frame for the last backward leg, keeping the axial turn explicit.
def start(k,m):
    row=COE[0][(k%72)*28:][:28]
    x=[a(t)+ball(EPS) for t in row]
    c=[sum(m[i+1]*x[14+2*i+j] for i in range(7))/sum(m) for j in (0,1)]
    return x[:14]+[v-c[i%2] for i,v in enumerate(x[14:])]

def advance(x,h,m,lam,n):
    # Convex hull of signed time fractions times an interval field.
    dx=pilot31.f(x,m,lam)
    tube=[u.union(u+h*v)+ball('0.004') for u,v in zip(x,dx)]
    for _ in range(10):
        ft=pilot31.f(tube,m,lam)
        y=[u+h*v for u,v in zip(x,ft)]
        assert all(t.is_finite() for t in y)
        if all(t.contains_interior(z) for t,z in zip(tube,y)):break
        tube=[t if t.contains_interior(z) else t.union(z)+ball('0.002') for t,z in zip(tube,y)]
    else:raise ValueError('whole-step Picard inclusion')
    for i in range(8):
        q=([A(0),A(0)]+tube[:14])[2*i:][:2]
        for j in range(i+1,8):
            d=pilot31.ss(q,tube[2*j-2:2*j])
            assert pilot31.dot(d,d)>a('0.05')
    head=pilot31.coeff(x,m,lam,n-1)
    tail=pilot31.coeff(tube,m,lam,n)
    out=[]
    data=[]
    err=A(0)
    for t,z in zip(head,tail):
        v=z[n]
        for c in reversed(t):v=c+h*v
        assert v.is_finite()
        out.append(v)
    # Round the two-dimensional position polynomials only. The error
    # includes rounding, all interval radii, and the whole-step tail.
    powers=[h**i for i in range(n+1)]
    for t,z in zip(head[:14],tail[:14]):
        c=[u*w for u,w in zip(t,powers)]
        b=[int((v.mid()*SCALE).floor().unique_fmpz()) for v in c]
        E=sum((v-A(d)/SCALE).abs_upper() for d,v in zip(b,c))+(powers[n]*z[n]).abs_upper()
        err=max(err,E.upper()); data.append(b)
    p=int((err*SCALE).upper().ceil().unique_fmpz())
    return out,[p,data]

def leg(k,sign,count,degree):
    assert 0<=k<=72 and sign in (1,-1)
    m=[A(1),*map(a,MASSES)]
    x=start(k,m)
    h=sign*horner(-2,A(0))/(144*count)
    steps=[]
    for j in range(count):
        try:x,r=advance(x,h,m,a(LAM),degree)
        except Exception:
            print('failed on',k,sign,j,flush=True);raise
        steps.append(r)
    return steps

def values(record,t):
    assert 0<=t<=1
    error=ball(F(record[0],SCALE))
    def value(row):
        y=A(row[-1])
        for c in reversed(row[:-1]):y=y*t+c
        return y/SCALE+error
    return [value(row) for row in record[1]]

def verify_faces(rows):
    # The same physical midpoint seen from opposite knots.
    pp=rows['left']; qq=rows['right']
    for i in range(72):
        left=values(pp[i][-1],A(1))
        right=values(qq[i][-1],A(1))
        if i==71:
            c=closure(A(0));cc,ss=c.cos(),c.sin()
            right=[w for x,y in zip(right[::2],right[1::2]) for w in (cc*x-ss*y,ss*x+cc*y)]
        if not all(x.overlaps(y) for x,y in zip(left,right)):raise ValueError(f'midpoint mismatch {i}')
        for legdata in [pp[i],qq[i]]:
            assert len(legdata)==rows['count']
            for (p,b) in legdata:
                assert F(p,SCALE)<F('1e-8') and len(b)==14 and all(len(row)==rows['degree'] for row in b)
            for s,t in zip(legdata,legdata[1:]):
                assert all(x.overlaps(y) for x,y in zip(values(s,A(1)),values(t,A(0))))

def build(start,stop,count,degree):
    ctx.prec=144
    d=dict(scale=SCALE,degree=degree,count=count,left=[],right=[],panels=[start,stop])
    worst=0
    for j in range(start,stop):
        for tag,k,sgn in [('left',j,1),('right',j+1,-1)]:
            u=leg(k,sgn,count,degree)
            d[tag].append(u)
            worst=max(worst,*[p for p,b in u])
        if j==start or j%6==5 or j+1==stop:
            print('through panel',j,'max error',worst/SCALE,flush=True)
    if start==0 and stop==72:verify_faces(d)
    return d

def packed(d):return (json.dumps(d,sort_keys=True,separators=(',',':'))+'\n').encode()
def source():
    b=gzip.decompress((BASE/'results/dense.json.gz').read_bytes())
    if sha256(b).hexdigest()!='19a6803ab8fc5650ee9db02a0a69d8b5be18ae0f7723ee0d8b1c43f31ca0bc11':
        raise ValueError('unrecognized continuous extension')
    d=json.loads(b)
    assert d['panels']==[0,72] and d['scale']==SCALE
    verify_faces(d)
    return d

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--pilot',type=int)
    ap.add_argument('--degree',type=int,default=14)
    ap.add_argument('--count',type=int,default=24)
    ap.add_argument('--record',action='store_true')
    args=ap.parse_args()
    if args.pilot is not None:
        d=build(args.pilot,args.pilot+1,args.count,args.degree)
    else:
        d=build(0,72,args.count,args.degree)
        b=packed(d)
        path=BASE/'results/dense.json.gz'
        if args.record:path.write_bytes(gzip.compress(b,compresslevel=6,mtime=0))
        if gzip.decompress(path.read_bytes())!=b:raise ValueError('Continuous tape mismatch')
        print('Dense tape uncompressed SHA-256',sha256(b).hexdigest())

