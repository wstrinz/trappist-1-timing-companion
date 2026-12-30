"""Numerical odd Floquet screening of a corrected planar multiple-shooting center."""
from recenter import *
import numpy as np

def run(arg):
    if arg=="nominal":xx=X;period=T;mu=F(0);tag="nominal"
    else:
        source=Path(arg);p=read(source)
        xx=[[a(v) for v in row] for row in p["knots"]];period=a(p["period"]);mu=F(p["mass_offset"])
        tag=source.parent.name+"-"+source.stem
    mm=m[:];mm[3]+=a(mu)
    proc=subprocess.Popen([str(ROOT/"probe-odd"),"6"],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    keep=[j for j in range(14) if j not in phase];I=M([[int(i==j) for j in range(14)] for i in range(14)])
    P=M([[int(i==j) for j in keep] for i in keep])
    for k,x in enumerate(xx):
        y=xx[(k+1)%72];N=M([[y[i+1],-y[i]] for i in range(0,28,2)])
        L=cut(I-N*cut(N,phase,[0,1]).inv()*cut(I,phase,range(14)),keep,range(14))
        cols=[]
        for j in keep:
            values=[period/72,A(0)]
            for v in mm:values.extend([v,A(0)])
            for i in range(14):values.extend([x[2*i],A(0),x[2*i+1],A(0),A(0),A(int(i==j))])
            proc.stdin.write(" ".join(v.mid().str(25,radius=False) for v in values)+"\n");proc.stdin.flush()
            raw=list(map(A,proc.stdout.readline().split()));assert len(raw)==84
            assert all(v.is_zero() for v in raw[4::6]) # exact planar reflection in the proposal
            cols.append(raw[5::6])
        P=L*M(cols).transpose()*P
        P=M([[v.mid() for v in r] for r in P.tolist()])
    proc.stdin.close();assert proc.wait()==0
    eig=np.linalg.eigvals(np.array([[float(v.mid()) for v in row] for row in P.tolist()]))
    out=dict(mass_offset=str(mu),eigenvalues=[[float(v.real),float(v.imag)] for v in eig],
             spectral_radius=float(max(abs(eig))),distance_to_one=float(min(abs(eig-1))),
             source_sha=sha(Path(arg)) if arg!="nominal" else score["center"],numerical_only=True)
    (ROOT/f"vertical-screen-{tag}.json").write_text(json.dumps(out,indent=2))
    print(tag,out["spectral_radius"],out["distance_to_one"],flush=True)
if __name__=="__main__":run(sys.argv[1])
