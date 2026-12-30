"""Small exact half-space consistency test and explicit Farkas witnesses."""
from fractions import Fraction as F
from hashlib import sha256
def dot(a,x):return sum((q*t for q,t in zip(a,x,strict=True)),F(0))
def test(conditions,dimension):
    # A row a x <= b. Leave satisfied constraints alone. A violated new row
    # is feasible iff its boundary has a feasible point in the earlier set,
    # by the segment from any hypothetical solution to the previous point.
    x=[F(0)]*dimension
    for i,(a,b) in enumerate(conditions):
        if dot(a,x)<=b:continue
        if not any(a):return None,{i:F(1)}
        j=max(range(dimension),key=lambda h:abs(a[h]))
        earlier=conditions[:i]
        coeff=[u[j]/a[j] for u,v in earlier]
        restriction=[([p-l*q for h,(p,q) in enumerate(zip(u,a,strict=True)) if h!=j],v-l*b)
                        for l,(u,v) in zip(coeff,earlier,strict=True)]
        y,w=test(restriction,dimension-1)
        if y is None:
            lam=-sum(t*coeff[k] for k,t in w.items())
            assert lam>0
            w[i]=lam
            return None,w
        x=y[:j]+[F(0)]+y[j:]
        x[j]=(b-dot(a,x))/a[j]
    return x,None
def consistent(rows):
    # A deterministic permutation only affects speed and witness choice.
    assert len(rows)>0
    order=sorted(rows,key=lambda s:sha256(s.encode('ascii')).digest())
    constraints=[(list(map(F,rows[k][0])),F(rows[k][1])) for k in order]
    n=len(constraints[0][0])
    assert all(len(a)==n for a,b in constraints)
    x,w=test(constraints,n)
    if x is not None:
        assert all(dot(a,x)<=b for a,b in constraints)
        return x,None
    assert 1<=len(w)<=n+1 and min(w.values())>0
    # A witness is checked directly on the original, uneliminated rows.
    for j in range(n):assert sum(constraints[k][0][j]*q for k,q in w.items())==0
    margin=-sum(constraints[k][1]*q for k,q in w.items())
    assert margin>0
    return None,{order[k]:v/margin for k,v in w.items()}
if __name__=='__main__':
    assert __debug__
    rows={'x':([1,0,0],1),'y':([0,1,0],2),'z':([0,0,1],3),'sum':([-1,-1,-1],-6)}
    v,c=consistent(rows);assert v==[1,2,3] and c is None
    rows['sum']=([-1,-1,-1],-7)
    v,c=consistent(rows);assert v is None and c=={k:F(1) for k in rows}
    assert consistent({'false':([0,0,0],-10)})==(None,{'false':F(1,10)})
    print('Boundary, disjoint and constant controls passed.')

