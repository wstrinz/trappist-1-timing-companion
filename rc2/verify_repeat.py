from boot import *
import boxes as b, witness as wit,screen
from fractions import Fraction as F
from itertools import combinations
def read(n):return json.loads((ROOT/n).read_bytes())
def audit():
 b.geo=b.setup()
 for drop in [0,1,3,9]:
    if drop!=9:
        assert json.loads(json.dumps(screen.screen(drop),default=str))==read(f'drop{drop}.json')
    b.solve(drop,True)
    actual=list(map(F,read(f'lower{drop}.json')['values']))
    assert all(a>=x for a,x in zip(actual,b.goals if drop==9 else b.targets))
 wit.setup_edge()
 def verify(record,idx,i,limit):
    proof=wit.check(record['trial'],idx,*b.opts[i])
    assert proof['upper']<=limit
    if len(idx)==159:assert digest_record(proof)==record['digest']
    else:assert json.loads(json.dumps(proof,default=str))==record
    print('bracket',len(idx),i,float(proof['upper']),flush=True)
 for i,h in enumerate('4058.373905 4026.819019 3967.417215 4245.537306 4212.529010 4147.876034'.split()):
    verify(read('upper.json')[str(i)],list(range(159)),i,F(h))
 c=read('counter.json')
 for drop in ['5','01','03','13','3']:
    idx=[j for j in range(9) if str(j) not in drop]
    i,row=c[drop] if drop=='3' else (0,c[drop])
    assert i==(3 if drop=='3' else 0)
    verify(row,idx,i,b.targets[i]-F('.000001'))
 # Recheck the five earlier direct examples at edge-on tilt too.
 for j in [2,4,6,7,8]:
    t=read('controls.json')[b.keys[j]]['trial']
    idx=[i for i in range(9) if i!=j]
    trial=dict(point=[F(t['s']),F(t['psi']),F(t['S'])*86400,(F(t['epoch'])-8000)*86400],sign=-1,labels=[b.obs[i][1]+[0,4,119,96,82,75,67,0,67][i] for i in idx])
    assert wit.check(trial,idx,0,0)['upper']<b.targets[0]
 # Every failing subset lies in at least one of the nine counterexample domains.
 for j in range(1,512):
    s={i for i in range(9) if j>>i&1}
    good={2,4,5,6,7,8}<=s and len(s&{0,1,3})>=2
    assert good==any(s>=set(range(9))-{i} for i in [0,1,3])
    if not good:assert any(s.isdisjoint(x) for x in [{2},{4},{5},{6},{7},{8},{0,1},{0,3},{1,3}])
    if good:assert (3 in s)==any(s>=set(range(9))-{i} for i in [0,1])
 save('repeat-verified.json',dict(branches=[len(read(f'drop{i}.json')) for i in [0,1,3]],nonempty=511,upper=6))
 print('PASS central classification, six-entry classification and 159 bounds')
if __name__=='__main__':audit()
