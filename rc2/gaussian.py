"""Two-point diagnostic on the locked synthetic P cadence. No recovered fits."""
from boot import *
import csv,zipfile,tempfile
from fractions import Fraction as F
from flint import arb as A,ctx
ctx.prec=120
def check(d):
 t=[F(x) for x in d['t']];o=d['orbit']
 assert len(t)==len(o)==33 and all(a<b for a,b in zip(t,t[1:]))
 assert abs(F(d['centers'][1])-F(d['centers'][0]))>600
 def a(x):return A(x.numerator)/x.denominator
 # SPD exponential kernel plus half identity
 b=[a((F(x)-F(y))*6250) for x,y in zip(*d['means'])]
 z=[a(F(v)) for v in d['vector']]
 def mat(i,j):
    if i==j:return A(1)
    if o[i]!=o[j]:return A(0)
    return (-a(abs(t[i]-t[j]))/300).exp()/2
 r=[q-sum(mat(i,j)*v for j,v in enumerate(z)) for i,q in enumerate(b)]
 dd=sum(x*(y+u) for x,y,u in zip(z,b,r))+2*sum(x*x for x in r)
 floor=(dd.sqrt()/(2*A(2).sqrt())).erfc()/2
 assert dd.sqrt()<A('3.775010') and floor>A('.02954')
 print('Mahalanobis upper',dd.sqrt(),'Gaussian risk lower',floor,flush=True)
 return dd.sqrt(),floor
if __name__=='__main__':check(json.loads((ROOT/'gaussian.json').read_bytes()))
