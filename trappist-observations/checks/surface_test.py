"""Independent algebra tests of the mass/time polynomial enclosure.

The Python product expands every nonzero pair, without the native degree
summation shortcut. Multiplication is checked even for the dropped terms.
"""
from pathlib import Path
import sys
sys.path[:0]=[str(Path(__file__).resolve().parents[1]),str(Path(__file__).resolve().parents[1]/'validation')]
import surface as sf
from common import *
import dense
from math import comb,isqrt
from functools import lru_cache
from itertools import product
D,S,L,N=sf.D,sf.S,sf.L,sf.N
exps=tuple((i,d-i) for d in range(D+1) for i in range(d+1))
index={v:i for i,v in enumerate(exps)}
pairs=[[(k,index[i-u,j-v]) for k,(u,v) in enumerate(exps) if u<=i and v<=j] for i,j in exps]
def coefficients(tape,k,row):
    start=(k*28+row)*L
    return list(tape[start:start+L])
def magnitude(v):return sum(map(abs,v))
def nearest(n,d):
    a,r=divmod(abs(n),d)
    return (1 if n>=0 else -1)*(a+int(2*r>=d))
def product2(p,q):
    x,e=p;y,f=q
    loss=magnitude(x)*f+magnitude(y)*e+e*f
    a=[0]*L
    nz=[(i,j,y[k]) for k,(i,j) in enumerate(exps) if y[k]]
    for k,(u,v) in enumerate(exps):
        if not x[k]:continue
        for i,j,t in nz:
            val=x[k]*t
            if i+j+u+v>D:loss+=abs(val)
            else:a[index[i+u,j+v]]+=val
    z=[nearest(v,S) for v in a]
    loss+=sum(abs(x-S*t) for x,t in zip(a,z,strict=True))
    return z,-(-loss//S)
def unary(p,root):
    x,e=p
    bottom=2*x[0]-magnitude(x)-e
    assert bottom>0
    y=[isqrt(x[0]*S) if root else nearest(S*S,x[0])]
    for k,row in enumerate(pairs[1:],1):
        if root:
            y.append(nearest(S*x[k]-sum(y[i]*y[j] for i,j in row if i*j),2*y[0]))
        else:y.append(nearest(-sum(x[i]*y[j] for i,j in row if i),x[0]))
    if root:
        z,r=product2((y,0),(y,0))
        loss=sum(abs(t-v) for t,v in zip(z,x,strict=True))+e+r
        denom=2*y[0]-magnitude(y)+isqrt(bottom*S)
    else:
        z,r=product2((y,0),p)
        loss=abs(z[0]-S)+magnitude(z[1:])+r
        denom=bottom
    assert denom>0
    return y,-(-loss*S//denom)
def calculate(coeff):
    rows=sf.initial().decode('ascii').splitlines()
    states,g,*_=map(int,rows[0].split())
    leaf=[]
    for x in rows[g+2:g+4]:
        m,*a0=map(int,x.split())
        c=[0]*L;c[0]=m
        for i,v in enumerate(a0[:-1],1):c[index[i,0]]=v
        leaf.append((c,a0[-1]))
    p=[(v,0) for v in coeff]+leaf
    assert len(p)==30 and states==28
    for rule in rows[31:g+1]:
        op,*arg=rule.split()
        i=int(arg[0])
        if op=='c':v=[i]+[0]*(L-1),int(arg[1])
        elif op in ('i','s'):v=unary(p[i],op=='s')
        elif op=='*':v=product2(p[i],p[int(arg[1])])
        else:
            assert op in '+-'
            x,e=p[i];y,f=p[int(arg[1])]
            v=[j+(k if op=='+' else -k) for j,k in zip(x,y,strict=True)],e+f
        assert magnitude(v[0])+v[1]<2**63
        p.append(v)
    assert len(p)==g
    output=[p[j] for j in map(int,rows[g+1].split())]
    result=[]
    for z,(y,f) in zip(coeff,output,strict=True):
        for k,(i,j) in enumerate(exps):
            if j:y[index[i,j-1]]-=j*z[k]
        result.append(magnitude(y)+f)
    return result

def replay_piece(tape,log,k):
    data=[coefficients(tape,k,i) for i in range(28)]
    witness=calculate(data)
    assert witness==log[k][2:]
    if k==0:
        # A change away from the entrance preserves the entrance value.
        data[0][index[0,1]]+=S//10**7
        changed=calculate(data)
        assert max(changed)>S//10**8 and changed!=witness
    return witness
def faces(info,tape):
    assert len(tape)==72*N*28*L
    maximum=0
    for panel in range(72):
        for i in range(28):
            start=[round(v[panel*28+i]*S) for v in COE]+[0]*(D+1-len(COE))
            for step in range(N):
                c=coefficients(tape,panel*N+step,i)
                assert start==[c[index[j,0]] for j in range(D+1)]
                start=[sum(c[index[j,k]] for k in range(D-j+1)) for j in range(D+1)]
            if panel<71:
                other=[round(v[(panel+1)*28+i]*S) for v in COE]+[0]*(D+1-len(COE))
                maximum=max(maximum,sum(abs(x-y) for x,y in zip(start,other,strict=True)))
    assert F(maximum,S)<F('1e-7')
    return F(maximum,S)
def nominal(info,tape):
    reference=dense.source()
    count=reference['count']
    assert (2*count)%N==0
    n=2*count//N
    # Compare the polynomials on each true signed subinterval after the
    # exact affine change of variable u=(h+sign*z)/n. Use one denominator.
    assert dense.SCALE%S==0
    denom=(n**D)*dense.SCALE
    def basis(h,sign):
        return [[(j,comb(j,i)*(h**(j-i))*sign**i*n**(D-j)*(dense.SCALE//S))
                for j in range(i,D+1)] for i in range(D+1)]
    table={(h,k):basis(h,k) for h in range(n+1) for k in (-1,1)}
    largest=0;boundary=A(0)
    theta=closure(A(0));cc,ss=theta.cos(),theta.sin()
    cases=0;limit=F(0)
    for k in range(72):
        for side,sign in [('left',1),('right',-1)]:
            for j,(radius,values) in enumerate(reference[side][k]):
                m=j if sign>0 else 2*count-j-1
                ix,r=divmod(m,n)
                t=table[r+(sign<0),sign]
                target=[]
                assert len(values)==14
                for i,ref in enumerate(values):
                    c=coefficients(tape,k*N+ix,i)
                    z=[c[index[0,j]] for j in range(D+1)]
                    v=[sum(z[q]*mult for q,mult in row) for row in t]
                    assert len(ref)<=len(v)
                    b=[w*n**D for w in ref]+[0]*(len(v)-len(ref))
                    if k==71 and sign<0:
                        if i%2==0:last=v,b
                        else:
                            x,mass=last
                            for pos,dx,dy in ((x,cc,-ss),(v,ss,cc)):
                                diff=sum(abs(A(c0)-(dx*c1+dy*c2)) for c0,c1,c2 in zip(pos,mass,b,strict=True))
                                boundary=max(boundary,diff.upper())
                    else:largest=max(largest,sum(abs(a0-w) for a0,w in zip(v,b,strict=True)))
                    cases+=1
                limit=max(limit,F(radius,dense.SCALE))
    max_error=max(F(largest,denom),up(boundary/denom,10**18))
    assert cases==72*2*count*14 and max_error<F('1e-7')
    assert max_error+limit+info['continuous']<F('1e-6')
    return dict(substeps=cases//14,dimensions=cases,central_difference=max_error,
                nominal=limit,atlas=info['continuous'])
def run():
    ctx.prec=160
    info,data=sf.metadata()
    tape=memoryview(data).cast('q')
    log=[list(map(int,row.split())) for row in sf.gzip.decompress(sf.LOG.read_bytes()).splitlines()[1:-1]]
    pieces={k:replay_piece(tape,log,k) for k in [0,35*N+N//2,72*N-1]}
    seams=faces(info,tape)
    joint=nominal(info,tape)
    print('Distinct graph check on',len(pieces),'full steps, all interior faces, largest unrotated seam',float(seams))
    print('Common nominal grid, every fraction of',joint['substeps'],'intervals, worst',float(joint['central_difference']))
    return dict(tape=info['tape'],defects=pieces,face=seams,comparison=joint)
if __name__=='__main__':
    dest=BASE/'results/surface-test.json'
    if '--record' in sys.argv:assert not dest.exists()
    save_or_check(dest,run(),'--record' in sys.argv)

