from boot import *
import aliases as aa
from fractions import Fraction as F
from collections import Counter
A=10**10
U=10**18
def ceil(a,b=1):return -((-a)//b)
def cut(lo,hi,r,s,z):
 # lo*r <= z <= hi*r, r positive. r,s current endpoints
 def upper(x,y):
    nonlocal r,s
    if x>0:s=min(s,y//x)
    elif x<0:r=max(r,ceil(y,x))
    elif y<0:s=-1
 upper(lo,z[1]);upper(-hi,-z[0])
 return r,s
def cell_info(d,j):
 g=[];C=[];L=[];H=[]
 for i,q in enumerate(d['cells'][j]):
    gl,gh=map(F,q['gain']);g.append((gl,gh))
    assert gl>0 and gl-aa.W[i]==g[0][0]-24 and gh-aa.W[i]==g[0][1]-24
    a,b=map(F,q['az']);c,e=map(F,q['residual'])
    k=d['event'][i];f=F(k['half_turns'])
    assert F(k['front'])>F(d['star']['position'])+F(k['sky_error']) and F(k['delay_model'])<F('.0016')
    v=gh*F(k['delay_model'])/300
    C.append((a+b+c+e)/2);L.append(v);H.append((b-a+e-c)/2+f+v)
 return g,C,L,H
def screen(drop,B=4400):
 d,obs=aa.data()
 keep=[i for i in range(9) if str(i) not in str(drop)]
 assert all(x in keep for x in [6,7,8])
 span=max(obs[i][2] for i in keep)-min(obs[i][2] for i in keep)
 hi=ceil(U*F('37000.0032')/(150*(span-2*B)))
 result=[]
 for cell in range(64):
    G,C,L,H=cell_info(d,cell)
    for sign in (-1,1):
        # K_i = G_i*phi - psi + offset_i + slope_i / R
        terms={}
        for t in keep:
            i,n,y,w=obs[t];dt=y-obs[7][2]
            a=sign*C[i]+L[i]-n
            terms[t]=(a,H[i],G[i][1 if dt<0 else 0]*dt,G[i][0 if dt<0 else 1]*dt,G[i][1]*B)
        # two pivot rows b1964 and h59, integers 0 and kh mod 22
        rules={}
        for t in keep:
            if t in [6,7]:continue
            p=aa.W[obs[t][0]]-2;q=22-p
            parts=[(22,t),(-p,7),(-q,6)]
            a=sum(s*terms[l][0] for s,l in parts)
            b=sum(abs(s)*terms[l][1] for s,l in parts)
            e=sum(abs(s)*terms[l][4] for s,l in parts)
            lo=sum(s*terms[l][2 if s>=0 else 3] for s,l in parts)-e
            up=sum(s*terms[l][3 if s>=0 else 2] for s,l in parts)+e
            rules[t]=(q,((a-b)*A)//1,ceil((a+b)*A),(lo*A)//1,ceil(up*A))
        order=[t for t in (8,0,5,4,2,1,3) if t in rules]
        def recurse(ix,k,r,s):
            if ix==len(order):
                assert r>0
                # retrieve phi,psi from all exact pair differences
                R=(F(U,s),F(U,r));z={}
                for l,v in k.items():
                    a,b,lo,up,e=terms[l]
                    z[l]=(v-a-b-max(up/R[0],up/R[1])-e/R[0],v-a+b-min(lo/R[0],lo/R[1])+e/R[0])
                cuts=[]
                for l in k:
                    for m in k:
                        delta=aa.W[obs[l][0]]-aa.W[obs[m][0]]
                        if delta>0:cuts.append(((z[l][0]-z[m][1])/delta,(z[l][1]-z[m][0])/delta))
                        if delta==0 and z[l][0]>z[m][1]:return
                phi=max(x for x,y in cuts),min(y for x,y in cuts)
                if phi[1]<phi[0]:return
                angles=[]
                for l,v in z.items():
                    vals=[f*g for f in phi for g in G[obs[l][0]]]
                    angles.append((min(vals)-v[1],max(vals)-v[0]))
                psi=max(x for x,y in angles),min(y for x,y in angles)
                if psi[0]<=psi[1]:result.append(dict(cell=cell,sign=sign,clock=R,psi=psi,s=(F(cell-32,32),F(cell-31,32)),K=[k.get(l,0) for l in range(9)]))
                return
            l=order[ix];q,a,b,c,e=rules[l]
            offset=q*k[6]*A
            low=ceil((offset+a)*U+min(c*r,c*s),22*A*U)
            high=((offset+b)*U+max(e*r,e*s))//(22*A*U)
            if l==8:low=max(low,k[6]-80) # strictly positive h turn gap
            for v in range(low,high+1):
                y=22*A*v-offset
                r0,s0=cut(c,e,r,s,((y-b)*U,(y-a)*U))
                if r0<=s0:
                    k[l]=v;recurse(ix+1,k,r0,s0)
        for kh in range(66,88):recurse(0,{7:0,6:kh},0,hi)
 print(drop,len(result),Counter((x['sign'],tuple(x['K'])) for x in result).most_common(5),flush=True)
 return result
if __name__=='__main__':
 for l in sys.argv[1:] or ['3','1','0']:save(f'drop{l}.json',screen(l))
