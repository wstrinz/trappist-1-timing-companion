"""Enclose a full real mass slab using point tapes and a verified complex disk."""
from complex_domain import *
from mass_curve import product
from math import cos,pi
import os

def chebyshev(poly):
    out=[poly[-1]]
    for c in reversed(poly[:-1]):
        nxt=[F(0)]*(len(out)+1);nxt[0]=c;nxt[1]=out[0]
        for j,v in enumerate(out[1:],1):
            nxt[j-1]+=v/2;nxt[j+1]+=v/2
        out=nxt
    return out

def remainder_factor(nodes,r):
    assert r>1 and max(nodes)==1 and min(nodes)==-1
    assert nodes==[-z for z in reversed(nodes)] and len(set(nodes))==len(nodes)
    omega=[F(1)]
    for z in nodes:omega=product(omega,z)
    denominator=r if F(0) in nodes else F(1)
    for z in nodes:
        if z>0:denominator*=r*r-z*z
    return r/(r-1)*sum(map(abs,chebyshev(omega)))/denominator

def weights(n,r,nodes=None):
    assert 3<=n<=101 and r>1
    den=1<<32
    if nodes is None:nodes=[F(round(cos(pi*j/(n-1))*den),den) for j in range(n)]
    assert len(nodes)==n
    factor=remainder_factor(nodes,r)
    basis=[]
    for z in nodes:
        pol=[F(1)];div=F(1)
        for w in nodes:
            if z!=w:pol=product(pol,w);div*=z-w
        basis.append([v/div for v in chebyshev(pol)])
    return nodes,M([[a(v) for v in row] for row in zip(*basis)]),factor

def point_inputs():
    assert ctx.prec==256
    polyfile=ROOT/"family-polynomial.json"
    ctrl=read(ROOT/"native-controls.json");assert ctrl["graph"]==sha(ROOT/"adm-2.graph") and ctrl["source"]==sha(ROOT/"interval_flow.cpp")
    poly=[list(map(a,row)) for row in read(polyfile)["coefficients"]]
    for j in phase:poly[0][j]=X[0][j];assert all(row[j].is_zero() for row in poly[1:])
    return poly,sha(polyfile)

def physical_point(k,v,poly,poly_sha,flow):
    assert ctx.prec==256 and abs(v)<=1 and 0<=k<72
    folder=ROOT/"spectral-points"/poly_sha;folder.mkdir(parents=True,exist_ok=True)
    file=folder/f"{k:02}-{v.numerator}_{v.denominator}.json";native=sha(ROOT/"native-controls.json")
    if file.exists():
        p=read(file);assert (p["panel"],p["normalized_mass"],p["native"],p["polynomial"])==(k,str(v),native,poly_sha)
    else:
        s=a(v)
        def state(j):
            u=poly[-1][j]
            for row in reversed(poly[:-1]):u=row[j]+s*u
            return u
        x=[state(28*k+j) for j in range(28)]
        y=flow(x+[m[3]+s*delta,state(-2)])
        if k==71:
            ang=state(-1);y=rot(nominal_rot(y),ang.cos(),ang.sin())
        r=[w-state(28*((k+1)%72)+j) for j,w in enumerate(y)]
        p=dict(panel=k,normalized_mass=str(v),native=native,polynomial=poly_sha,signed=[w.str(65,more=True) for w in r])
        tmp=file.with_suffix(f".{os.getpid()}.tmp");tmp.write_text(json.dumps(p))
        if file.exists():
            assert read(file)==p;tmp.unlink()
        else:tmp.replace(file)
    return file,list(map(A,p["signed"]))

def run(diskfile,half,n,center=None,filename=None):
    ctx.prec=256
    disk=read(diskfile);h=F(half);origin=F(disk["center"]);b=origin if center is None else F(center);k=disk["panel"]
    outer=F(disk["outer"])-abs(b-origin)
    assert h>0 and outer>h and abs(b)+h<=1
    assert disk["controls"]==sha(ROOT/"complex-controls.json")
    poly,poly_sha=point_inputs();assert poly_sha==disk["polynomial"]
    nodes,W,factor=weights(n,outer/h)
    flow=NativeFlow(ROOT/"adm-2.graph",224,24,64,0)
    data=[];pins=[]
    for z in nodes:
        file,r=physical_point(k,b+h*z,poly,poly_sha,flow)
        pins.append([file.name,sha(file)]);data.append(r)
    flow.close()
    coef=W*M(data)
    residual=list(map(A,disk["row_bounds"]))
    if disk["spatial_dimension"]==3:residual=[v for i,v in enumerate(residual[:42]) if i%3!=2]
    else:residual=residual[:28]
    tail=[(a(factor)*v).upper() for v in residual]
    upper=[(sum(coef[j,i].abs_upper() for j in range(n))+tail[i]).upper() for i in range(28)]
    out=dict(panel=k,normalized_center=str(b),normalized_halfwidth=str(h),sample_count=n,
             normalized_interval=[str(b-h),str(b+h)],disk_sha=sha(diskfile),points=pins,
             interpolation_remainder_factor=str(factor),remainder=list(map(box,tail)),
             signed_chebyshev=[[v.str(65,more=True) for v in row] for row in coef.tolist()],row_upper=list(map(box,upper)))
    dest=ROOT/"spectral-seams";dest.mkdir(exist_ok=True)
    tag="-".join(str(v).replace("/","_") for v in (k,b,h,n))
    if filename is None:filename=f"{tag}.json"
    else:
        assert Path(filename).name==filename and filename.endswith(".json")
        assert disk["spatial_dimension"]==3 and disk["graph"]==sha(ROOT/"adm-3.graph")
        assert disk["scope"].startswith("Seam rows only on the entire complex disk")
        out.update(disk_file=diskfile.name,effective_disk_radius=str(outer))
    path=dest/filename;tmp=path.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(out,indent=1));tmp.replace(path)
    print("analytic interpolation",k,b,h,"rows upper",float(max(upper)),"remainder",float(max(tail)),flush=True)
if __name__=="__main__":run(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
