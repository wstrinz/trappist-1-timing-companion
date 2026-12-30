"""Exact dyadic transport to the native interval Taylor engine."""
from endpoint import *

class NativeFlow:
    def __init__(self,graph,precision,order,steps,degree,binary="interval-flow"):
        self.degree=degree
        self.proc=subprocess.Popen([str(ROOT/binary),str(graph),str(precision),str(order),str(steps),str(degree)],
                                   stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)

    def __call__(self,values,tangent=None):
        assert self.degree in (0,1)
        if self.degree:assert tangent is not None and len(tangent)==len(values)
        blocks=list(zip(values,tangent)) if self.degree else [[v] for v in values]
        result=self.jet(blocks)
        return ([v[0] for v in result],[v[1] for v in result]) if self.degree else [v[0] for v in result]

    def jet(self,blocks):
        assert all(len(row)==self.degree+1 for row in blocks)
        vals=[v for row in blocks for v in row]
        words=[]
        for v in vals:
            for end in (v.lower(),v.upper()):
                words.extend(str(i) for i in end.man_exp())
        self.proc.stdin.write(" ".join(words)+"\n");self.proc.stdin.flush()
        raw=list(map(int,self.proc.stdout.readline().split()))
        assert len(raw)==3*(len(blocks)-2)*(1+self.degree)
        result=[A((l,e)).union(A((h,e))) for l,h,e in zip(raw[::3],raw[1::3],raw[2::3])]
        stride=1+self.degree
        return [result[i:i+stride] for i in range(0,len(result),stride)]

    def close(self):
        self.proc.stdin.close();assert self.proc.wait()==0
