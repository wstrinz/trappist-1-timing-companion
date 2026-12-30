"""Validated infinity norm of interpolation on exact Chebyshev extrema."""
from flint import arb as A
from functools import lru_cache

@lru_cache(maxsize=8)
def interpolation_norm(N):
    K=16*N;stride=K//N;assert N>=2
    # The endpoint-weighted cosine sum is sin(Nt)*cot(t/2)/2.
    # The removable value at zero is N. Symmetry supplies negative angles.
    H=[A(N)]
    for m in range(1,K+1):
        if m%stride==0:H.append(A(0));continue
        t=A.pi()*m/K
        H.append((N*t).sin()*((t/2).cos()/(t/2).sin())/2)
    def at(m):
        m=abs(m)%(2*K)
        return H[min(m,2*K-m)]
    maximum=A(0)
    for i in range(K+1):
        v=A(0)
        for j in range(N+1):
            c=at(i-j*stride)+at(i+j*stride)
            v+=c.abs_upper()/(2 if j in (0,N) else 1)
        maximum=max(maximum,(v/N).upper())
    # Apply Bernstein twice to any signed sum of cardinal functions. At a
    # point of maximal absolute value its derivative vanishes; periodicity
    # gives a sample within pi/(2K). This also bounds vector interpolation.
    return (maximum/(1-(A.pi()*N/K)**2/8)).upper()
