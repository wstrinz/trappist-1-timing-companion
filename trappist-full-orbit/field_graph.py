"""Emit straight-line arithmetic graphs from the pinned ADM field for native interval jets."""
from fractions import Fraction as F
from pathlib import Path
import json,hashlib,sys
root=Path(__file__).resolve().parent
old=root.parent/"trappist-mass-continuation"
sys.path.insert(0,str(old))
from pilot31 import f

def build(dim):
    ops=[];cache={}
    class Node:
        def __init__(self,index,value=None):self.i=index;self.v=value
        def __add__(self,b):
            b=node(b)
            if self.v==0:return b
            if b.v==0:return self
            if self.v is not None and b.v is not None:return node(self.v+b.v)
            return emit("+",min(self.i,b.i),max(self.i,b.i))
        __radd__=__add__
        def __sub__(self,b):
            b=node(b)
            if self.i==b.i:return node(0)
            if b.v==0:return self
            if self.v is not None and b.v is not None:return node(self.v-b.v)
            return emit("-",self.i,b.i)
        def __rsub__(self,b):return node(b)-self
        def __neg__(self):return node(0)-self
        def __mul__(self,b):
            b=node(b)
            if self.v==0 or b.v==0:return node(0)
            if self.v==1:return b
            if b.v==1:return self
            if self.v is not None and b.v is not None:return node(self.v*b.v)
            return emit("*",min(self.i,b.i),max(self.i,b.i))
        __rmul__=__mul__
        def __truediv__(self,b):
            b=node(b)
            return self*(node(1/b.v) if b.v is not None else emit("i",b.i))
        def __rtruediv__(self,b):return node(b)/self
        def sqrt(self):return emit("s",self.i)
    def emit(*op):
        if op not in cache:
            cache[op]=Node(len(ops),F(op[1]) if op[0]=="c" else None);ops.append(op)
        return cache[op]
    def node(v):return v if isinstance(v,Node) else emit("c",str(F(v)))
    chart=json.loads((old/"inputs/chart35-proposal.json").read_bytes())
    pins=json.loads((root/"inputs/score36.json").read_bytes())
    assert hashlib.sha256((old/"pilot31.py").read_bytes()).hexdigest()==pins["source_sha256"]["pilot31.py"]
    assert hashlib.sha256((old/"inputs/chart35-proposal.json").read_bytes()).hexdigest()==pins["chart"]
    n=14*dim;q=[emit("x",i) for i in range(n+2)]
    m=[node(1)]+[node(F(z)) for z in chart["masses"]];m[3]=q[n]
    half=n//2;v=q[half:n]
    drift=[sum(m[i+1]*v[dim*i+k] for i in range(7))/sum(m) for k in range(dim)]
    ff=f(q[:half]+[v0-drift[i%dim] for i,v0 in enumerate(v)],m,node(F(chart["lambda_reference"])))
    recoil=[sum(m[i+1]*ff[half+dim*i+k] for i in range(7))/m[0] for k in range(dim)]
    out=[r*(q[-1]/72) for r in ff[:half]+[t+recoil[i%dim] for i,t in enumerate(ff[half:])]]
    data=[f"{n} {len(ops)}"]+[" ".join(map(str,op)) for op in ops]+[" ".join(str(r.i) for r in out)]
    (root/f"adm-{dim}.graph").write_text("\n".join(data)+"\n",encoding="ascii")
    print(dim,len(ops),"arithmetic nodes",flush=True)
if __name__=="__main__":
    for dim in (2,3):build(dim)
