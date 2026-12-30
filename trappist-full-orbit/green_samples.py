"""Bound the model shooting inverse on a certified real Chebyshev grid."""
from node_inverse import *
from lobatto_bound import interpolation_norm
import numpy as np
import os

def absrows(mat):
    return [sum(v.abs_upper() for v in row).upper() for row in mat.tolist()]

def float_matrix(rows):
    values=[];absolute_error=A(0);bound=A(0)
    for row in rows:
        approx=[float(v.mid()) for v in row];values.append(approx)
        absolute_error=max(absolute_error,sum((v-A(f)).abs_upper() for v,f in zip(row,approx)).upper())
        bound=max(bound,sum(A(abs(f)) for f in approx).upper())
    vals=np.array(values,dtype=np.float64)
    assert np.isfinite(vals).all() and bound<a("1e20")
    return vals,absolute_error,bound

def signed_product_bound(left,right):
    L,dL,l=float_matrix(left);B,dB,b=float_matrix(right)
    # Separate IEEE binary64 multiply and add ufuncs. No BLAS reductions
    # enter the product. The final nonnegative row sums may associate freely.
    assert np.finfo(np.float64).nmant==52 and L.shape[1]==B.shape[0]==26
    result=np.zeros((L.shape[0],B.shape[1]),dtype=np.float64)
    for j in range(26):result+=np.multiply.outer(L[:,j],B[j,:])
    largest=float(np.max(np.sum(np.abs(result),axis=1,dtype=np.float64)))
    assert np.isfinite(largest)
    u=a(F(1,2**52))
    # gamma_52 < 128 u. The absolute floor also covers underflow for every
    # term (input norms < 1e20). Conversion back to Arb preserves each double.
    return (A(largest)/(1-B.shape[1]*u)+128*u*l*b+dL*(b+dB)+l*dB+a("1e-260")).upper()

def sample(z,nodes,models):
    w=[]
    for j,t in enumerate(nodes):
        y=A(1)
        for i,s in enumerate(nodes):
            if i!=j:y*= (z-a(s))/a(t-s)
        w.append(y)
    def at(k):
        values=[r[k] for r in models]
        return sum((b*v for b,v in zip(values,w)),M(values[0].nrows(),values[0].ncols()))
    head=M(28,28)
    for j,i in enumerate(free):head[i,j]=1
    head[0,26]=1
    d=[head];prefix=[identity(28)];blocks=[]
    for k in range(72):
        b=at(k);block=cut(b,idx,idx);blocks.append(block)
        p=block*d[-1]
        for i in idx:
            p[i,25]+=b[i,28];p[i,27]+=b[i,29]
        d.append(p);prefix.append(block*prefix[-1])
    G=at(72);C=M(cut(d[-1]-head,rows,idx).tolist()+(G*head).tolist());ci=C.inv()
    assert all(v.is_finite() for v in ci.entries())
    terminal=cut(identity(28),rows,idx);pinv=[b.inv() for b in prefix]
    direct=max(norm(t) for t in prefix)*sum(norm(t) for t in pinv[1:])
    output=d[:-1]+[cut(identity(28),[25,27],idx)];maps=[t*ci for t in output]
    left=[row[:26] for block in maps for row in block.tolist()]
    level=max(sum(v.abs_upper() for v in row[26:]).upper() for block in maps for row in block.tolist())
    close=terminal*prefix[-1]
    cols=[(close*p).tolist() for p in pinv[1:]]
    right=[[v for col in cols for v in col[i]] for i in range(26)]
    return (signed_product_bound(left,right)+level+direct).upper(),level

def run(N,start,stop):
    ctx.prec=320;nodes=[];models=[];pins=[]
    for j in range(13):
        path=ROOT/"node-models"/f"{j:02}.json";doc=read(path);node=ROOT/"family-nodes"/f"{j:02}.json"
        assert doc["node_sha"]==sha(node);pins.append(sha(path));nodes.append(F(read(node)["normalized_mass"]))
        values=[]
        for k in range(72):
            values.append(M([list(map(a,row))+[a(doc["time"][k][i]),a(doc["angle"][i]) if k==71 else A(0)]
                             for i,row in enumerate(doc["matrix"][k])]))
        values.append(M([list(map(a,row)) for row in doc["levels"]]));models.append(values)
    folder=ROOT/"green-samples"/str(N);folder.mkdir(parents=True,exist_ok=True)
    for i in range(start,stop):
        assert 0<=i<=N
        dst=folder/f"{i:03}.json"
        if dst.exists() and "level_upper" in read(dst):
            assert read(dst)["models"]==pins
            continue
        val,level=sample((A.pi()*i/N).cos(),nodes,models)
        out=dict(N=N,index=i,models=pins,upper=box(val),level_upper=box(level),signed_green=True,norm="induced infinity norm of the full model inverse")
        tmp=dst.with_suffix(".tmp");tmp.write_text(json.dumps(out));tmp.replace(dst)
        print("model Green bound",i,float(val),flush=True)
    ellipse=ROOT/"family-inverse-p36-ellipse-2_1.json"
    if ellipse.exists() and all((folder/f"{i:03}.json").exists() for i in range(N+1)):
        join(N,ellipse)

def join(N,ellipsefile):
    ctx.prec=320;doc=read(ellipsefile);r=a(doc["ellipse_ratio"])
    assert r>1 and doc["certified"]
    points=[];levels=[]
    for i in range(N+1):
        p=read(ROOT/"green-samples"/str(N)/f"{i:03}.json")
        assert (p["N"],p["index"],p["models"])==(N,i,doc["samples"])
        points.append(A(p["upper"]));levels.append(A(p["level_upper"]))
    # Truncate the analytic Chebyshev series. Its tail in induced norm is
    # bounded by 2 M rho^-N/(rho-1) by the Cauchy integral for coefficients.
    # Use the validated uniform sum of absolute Lobatto cardinal functions.
    tail=(2*A(doc["shooting_inverse_norm"])*r**(-N)/(r-1)).upper()
    leb=interpolation_norm(N)
    cap=(leb*(max(points)+tail)+tail).upper()
    levelcap=(leb*(max(levels)+tail)+tail).upper()
    out=dict(N=N,uniform_inverse=box(cap),uniform_level_inverse=box(levelcap),max_real_sample=box(max(points)),chebyshev_tail=box(tail),
             interpolation_norm=box(leb),ellipse=sha(ellipsefile),sample_hashes=[sha(ROOT/"green-samples"/str(N)/f"{i:03}.json") for i in range(N+1)])
    dst=ROOT/f"family-green-{N}.json";tmp=dst.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(out,indent=2));tmp.replace(dst);print("uniform real Green",float(cap),flush=True)
if __name__=="__main__":
    if sys.argv[1]=="join":join(int(sys.argv[2]),Path(sys.argv[3]))
    else:run(*map(int,sys.argv[1:4]))
