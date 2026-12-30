"""A posteriori local angle evaluations, without assuming Keplerian motion.

The step has an interval acceleration bound away from its *frozen* central
force.  Invert the residual with fixed endpoints by the Dirichlet kernel.
"""
from curve import F,D,L,G,EPSXY,LO,HI,A,a,lower,ceil,isqrt
H=F(1,8)
def sample(f,t):
    assert f.low<=t<=f.high
    g=f.g
    l,u=g['rho']
    pos=8*t+f.j0
    i=min(int(pos//1),len(f.angle)-2)
    s=pos-i
    assert 0<=s<=1
    x,y=f.xs[i:i+2],f.ys[i:i+2]
    R=F(sum(isqrt(a0*a0+b0*b0) for a0,b0 in zip(x,y,strict=True)),2*D)
    assert R>F('.86')
    k=1/R**3
    # The time distance from the two endpoints averages to H/2.
    dr=g['radial_speed']*H/2+EPSXY+F(1,D)+F('1e-8')
    dk=3*dr/min(l,R)**4
    # Second time derivative plus k times the displacement. The
    # coefficients of order H^0 and H^2 cancel identically.
    m=k*H*H
    def b(w):return w+m*(w-w**3)/6+m*m*(7*w-10*w**3+3*w**5)/360
    def db(w):return (1+m*(1-3*w**2)/6+m*m*(7-30*w**2+15*w**4)/360)/H
    residual=g['force']+u*dk+2*(u+EPSXY)*k*m*m*F(7,360)
    assert 0<m<F('.026')
    e=ceil((EPSXY+H*H/8*residual)/(1-m/8),G)
    de=ceil(2*EPSXY/H+H/2*(residual+k*e),G)
    def est(row,c0,c1):return (row[0]*c0+row[1]*c1)/D
    c,d=b(1-s),b(s)
    v,w=-db(1-s),db(s)
    X,Y=est(x,c,d),est(y,c,d)
    vx,vy=est(x,v,w),est(y,v,w)
    ep=ceil(EPSXY+s*(1-s)*H*H/2*(residual+k*e),G)
    return (X,Y),(vx,vy),min(e,ep),de,i
def point(f,t):
    (X,Y),(vx,vy),e,de,i=sample(f,t)
    g=f.g
    l,u=g['rho']
    x,y=f.xs[i:i+2],f.ys[i:i+2]
    # The angle lift is fixed by the first rounded xy vector. Charge
    # its *display* rounding only; do not charge its xy error twice.
    dot=x[0]*X+y[0]*Y
    cross=x[0]*Y-y[0]*X
    assert dot>0
    turns=A.atan2(a(cross),a(dot))/(2*A.pi())
    tick=int((turns*G).mid().floor().unique_fmpz())
    assert abs(turns*G-tick)<2 and abs(turns)<a('.05')
    alpha=F('.0001')
    assert e<l*(alpha-alpha**3/6)
    angle=F(f.angle[i],L)+F(tick,G)
    er=ceil(e/(l*(1-alpha**2/6)*LO)+F(2,L)+F(2,G),G)
    assert abs(f.value(t)-angle)<=er+f.err
    # Local derivative and radius enclosures.  Use only outward integer
    # square roots for the norm of the interpolating polynomial.
    planar=X*X+Y*Y
    r=F(isqrt(int(planar*G*G)),G)
    rl=max(l,r-e);ru=min(u,r+e+F(1,G))
    assert F('.86')<rl<=ru
    K=X*vy-Y*vx
    loss=F('1.26')*e+(u+e)*de
    assert K-loss>0
    rate=(lower((K-loss)/(HI*ru**2),G),ceil((K+loss)/(LO*rl**2),G))
    assert rate[0]<=g['rate'][1] and rate[1]>=g['rate'][0]
    return angle,er,(lower(rl,G),ceil(ru,G)),rate

