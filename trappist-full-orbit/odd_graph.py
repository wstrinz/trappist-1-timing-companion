"""Restrict the pinned spatial ADM graph to the plane and fourteen odd tangents."""
from fractions import Fraction
from pathlib import Path
import hashlib,json

root=Path(__file__).resolve().parent
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def build():
    src=root/"adm-3.graph";control=json.loads((root/"column-controls.json").read_bytes())
    assert digest(src)==control["spatial"]
    lines=src.read_text().splitlines();n,total=map(int,lines[0].split())
    assert n==42 and len(lines)==total+2
    instructions=[l.split() for l in lines[1:-1]];outputs=list(map(int,lines[-1].split()))
    assert len(outputs)==42
    ops=[];cache={};constant={};size=28+14*14
    def emit(*op):
        if op not in cache:
            cache[op]=len(ops);ops.append(op)
            if op[0]=="c":constant[cache[op]]=Fraction(op[1])
        return cache[op]
    inputs=[emit("x",i) for i in range(size+2)]
    def c(x):return emit("c",str(Fraction(x)))
    zero,one,half=c(0),c(1),c("1/2")
    def add(a,b):
        if a==zero:return b
        if b==zero:return a
        if a in constant and b in constant:return c(constant[a]+constant[b])
        return emit("+",*sorted((a,b)))
    def sub(a,b):
        if a==b:return zero
        if b==zero:return a
        if a in constant and b in constant:return c(constant[a]-constant[b])
        return emit("-",a,b)
    def mul(a,b):
        if zero in (a,b):return zero
        if a==one:return b
        if b==one:return a
        if a in constant and b in constant:return c(constant[a]*constant[b])
        return emit("*",*sorted((a,b)))
    def inv(a):
        if a in constant:return c(1/constant[a])
        return emit("i",a)
    field_columns=[];planar=None
    for j in range(14):
        dual=[]
        for i,op in enumerate(instructions):
            kind=op[0]
            if kind=="x":
                assert int(op[1])==i
                if i>=42:v,d=inputs[size+i-42],zero
                elif i%3!=2:v,d=inputs[2*(i//3)+i%3],zero
                else:v,d=zero,one if j==i//3 else zero
            elif kind=="c":v,d=c(op[1]),zero
            else:
                a,da=dual[int(op[1])]
                if kind=="i":v=inv(a);d=sub(zero,mul(da,mul(v,v)))
                elif kind=="s":v=emit("s",a);d=zero if da==zero else mul(mul(half,inv(v)),da)
                else:
                    b,db=dual[int(op[2])]
                    if kind=="+":v,d=add(a,b),add(da,db)
                    elif kind=="-":v,d=sub(a,b),sub(da,db)
                    else:
                        assert kind=="*"
                        v,d=mul(a,b),add(mul(da,b),mul(a,db))
            dual.append((v,d))
        even=[];odd=[]
        for i,q in enumerate(outputs):
            v,d=dual[q]
            if i%3==2:assert v==zero;odd.append(d)
            else:assert d==zero;even.append(v)
        if planar is not None:assert even==planar
        planar=even;field_columns.append(odd)
    allcols=[]
    for j in range(14):
        for i in range(14):
            value=zero
            for k in range(14):
                value=add(value,mul(field_columns[k][i],inputs[28+14*j+k]))
            allcols.append(value)
    dst=root/"adm-normal-columns.graph"
    dst.write_text("\n".join([f"{size} {len(ops)}",*[" ".join(map(str,t)) for t in ops],
                                " ".join(map(str,planar+allcols))])+"\n",encoding="ascii")
    print("normal variational graph",size,"states",len(ops),"arithmetic nodes",flush=True)
    return dst

if __name__=="__main__":build()
