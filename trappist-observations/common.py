"""Common certificate inputs. V2 family and spatial finite-time results are premises."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import json, sys
from flint import arb as A, ctx
if not __debug__: raise RuntimeError("Use normal Python with assertions enabled")
ctx.prec=160
BASE=Path(__file__).resolve().parent
MASS=BASE.parent/'trappist-mass-continuation'
FLOW=BASE.parent/'trappist-full-orbit'
RANGE=BASE.parent/'trappist-spatial-range'
PIN={
  'index.json':'9ffdb2e7c7186c9934d11cd7c395dbbe2933d04fb4b4093fbe9dc1413968961e',
  'pilot31.py':'0f57a512e41de41c3ea31e304d39f5b06653de54bd84bd7b8392fb1f635f04e3',
  'chart35-proposal.json':'7def8e4620d9f1d2217f00c9c845b349dd25e45b8b9052b52a4da9a0f4658d16',
  'full-range-certificate.json':'b24ffcde6bfff2e3e9c1994adcf59cc3e11c67b3d0dc47a8dce32a9c42102a5d',
  'family-polynomial.json':'144aebf0506d1746f4fae324498b803774052ab38916bf235df119292c00a769',
  'range_field.py':'690093a0858238c7c696570b3f292859778a444512e4f8aaebc7c636d2f1a717',
  'range.json':'d8615040333329b87bbaad2b4aa74f201673cc1a5251736b034829fa6662fee6',
  'adm-2.graph':'5bfb4c24cf0283387a0192c53968bd185eafa7d72190ecfed909cc4b385af68a',
  'spitzer.json':'38c1bf9922a0437c2b3439035f9cdf06851b0d0818347cffd7a2b4f270fff71c',
  'geometry.json':'edd993ff1b797b048ed125df5d500a660d6d3b462ac3771557956591550a6500',
  'legacy-jwst.json':'5a14833de7e92dff35372b8714c5e7328351630a1d15a33907fb29ead19e66a1'}
def checked(path):
    b=path.read_bytes()
    if sha256(b).hexdigest()!=PIN[path.name]: raise ValueError('Input digest changed '+path.name)
    if path.suffix=='.json':return json.loads(b)
    return b

def a(z):
    if isinstance(z,A):return z
    q=F(z)
    return A(q.numerator)/q.denominator

def ball(r):return A(0,a(r).upper())
def up(x,p=10**15):return F(int((a(x)*p).upper().ceil().unique_fmpz()),p)
def down(x,p=10**15):return -up(-a(x),p)
def pair(x,p=10**15):return [str(down(x,p)),str(up(x,p))]
def interval(v):return a(v[0]).union(a(v[1]))
def save_or_check(path,value,record=False):
    b=(json.dumps(value,sort_keys=True,indent=1,default=str,allow_nan=False)+'\n').encode()
    if record:path.write_bytes(b)
    if path.read_bytes()!=b:raise ValueError('Certificate mismatch '+path.name)
    print(path.name,sha256(b).hexdigest(),flush=True)
def read_input(name):return checked(BASE/'inputs'/name)
P='bcdefgh'
W=[24,15,9,6,4,3,2]
CH=checked(MASS/'inputs/chart35-proposal.json')
V2=checked(FLOW/'full-range-certificate.json')
POLY=checked(FLOW/'family-polynomial.json')
THM=checked(RANGE/'range.json')
checked(MASS/'pilot31.py')
checked(RANGE/'range_field.py')
assert V2['chart']==PIN['chart35-proposal.json'] and V2['polynomial']==PIN['family-polynomial.json']
assert V2['reference_masses']==CH['masses'] and CH['windings']==W
assert F(V2['adm_lambda'])==F(CH['lambda_reference'])>0
assert V2['mass_interval']==['0.000013063','0.000013083']
assert F(POLY['parameter_size'])==F('1e-8')
EPS=F(V2['radius'])
assert EPS==F('1e-16') and V2['panels']==72
assert POLY['exact_phase']=={'1':'0','5':CH['phase_y_d']}
COE=[[F(z) for z in r] for r in POLY['coefficients']]
for i,v in POLY['exact_phase'].items():
    assert all(row[int(i)]==0 for row in COE[1:])
    COE[0][int(i)]=F(v)
assert len(COE)==13 and all(len(row)==2018 for row in COE)
def horner(i,s):
    u=a(COE[-1][i])
    for row in COE[-2::-1]:u=u*s+a(row[i])
    return u+ball(EPS)
MASSES=list(map(F,CH['masses']))
LAM=F(CH['lambda_reference'])
def base_angle():return 2*a(CH['return_u']).atan()
def closure(s):return base_angle()+horner(-1,s)
def gains(s):return [w+closure(s)/(2*A.pi()) for w in W]

sys.path[:0]=[str(MASS),str(RANGE)]
import pilot31, range_field as rf
assert Path(pilot31.__file__).resolve()==MASS/'pilot31.py'
assert Path(rf.__file__).resolve()==RANGE/'range_field.py'

