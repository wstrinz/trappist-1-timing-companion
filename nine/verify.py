"""No SciPy optimizer. Reconstruct every alias and proof leaf, then mutate one weight."""
from boot import *
import nine as n,controls
import aliases as a
from fractions import Fraction as F
d,obs=a.data()
# Prove the two initialization guards in solve are redundant, including on rejected branches.
assert len(d['cells'])==64
for i in [0,1]:
 assert 0<a.fs.gain(d,i)[0]<=a.fs.gain(d,i)[1]<25
 assert all(abs(F(v))<1 for c in d['cells'] for t in ('az','residual') for v in c[i][t])
assert obs[7][2]-obs[0][2]>200000000 and 150*(200000000-8800)/37000.0032>800000
assert 0<=obs[1][2]-obs[0][2]<300000000
# |z_b|,|z_c| <= |n+K|+initial+residual+event+G(dt+B)/R <10000.
assert 100+4+25*F(300004400,800000)<10000
assert 20000/9<3000 and 25*3000+10000<100000
assert json.loads(json.dumps(a.solve(d,obs),default=str))==json.loads((ROOT/'aliases.json').read_bytes())
sys.argv=['verify.py','--check']
n.run()
q=n.init()[0]
v=json.loads((ROOT/'nine.json').read_bytes())['trees'][0]['u']['0']
rows=n.chart(q)
assert n.bound(q,rows,False,0,v)>4057
v[0]+=1
try:n.bound(q,rows,False,0,v)
except AssertionError:print('PASS corrupted dual rejected')
else:raise AssertionError('corrupted weight accepted')
controls.run()
save('verified.json',{k:hashlib.sha256((ROOT/k).read_bytes()).hexdigest() for k in ['aliases.json','nine.json','controls.json']})
print('PASS exact nine, removal controls')
