"""Choose a mass grid by an a priori Cauchy error and enclose one physical panel slab."""
from family_columns import sweep,nodes_for,column_folder
from family_column_bound import measure,derivative_disk,real_jet_error
from spectral_seam import *
import argparse
from functools import lru_cache

@lru_cache(maxsize=256)
def factor_at(n,ratio):return remainder_factor(nodes_for(n),ratio)

def grid_size(disk,ratio,mode,tail_budget,count=1):
    eta=F(disk["unknown_perturbation"]);r=F("1e-16");assert eta>r
    bound=max(A(v) for i,v in enumerate(disk["row_bounds"]) if (i%3!=2)==(mode=="planar"))
    short_grid=[5,7,9,11] if mode=="normal" and F(tail_budget)>=F("1e-8") else []
    for n in [*short_grid,13,15,17,19,*range(21,102,4)]:
        if n<count:continue
        err=bound*a(factor_at(n,ratio)/(eta-r))
        if err<a(tail_budget):return n,err
    raise ArithmeticError("no mass grid satisfies the requested remainder budget")

def available_wide(k,b,h):
    for path in (ROOT/"complex-domains").glob(f"centered-{k}-*-scale-*.json"):
        doc=read(path)
        if doc["spatial_dimension"]==3 and F(doc["unknown_perturbation"])>F("1e-16") and F(doc["outer"])-abs(b-F(doc["center"]))>h:
            yield path.name

def run(k,cell_id,mode,order,steps,shard,count,tail_budget,compact,directed,center=None,half=None,diskfile=None,realjet=None,mixed=False):
    assert 0<=shard<count and mode in ("normal","planar");ctx.prec=256
    r="1e-16";path=ROOT/"domain-cover"/f"{k:02}.json"
    cell=read(path)["cells"][cell_id];assert (center is None)==(half is None)
    b,h=(F(cell["center"]),F(cell["halfwidth"])) if center is None else (F(center),F(half))
    assert diskfile is not None or abs(b-F(cell["center"]))+h<=F(cell["halfwidth"])
    fp,disk,outer=derivative_disk(k,b,h,diskfile)
    n,err=grid_size(disk,outer/h,mode,tail_budget,count)
    if diskfile is None:
        diskfile=fp.name
        for name in available_wide(k,b,h):
            _,other,R=derivative_disk(k,b,h,name)
            other_n,other_error=grid_size(other,R/h,mode,tail_budget,count)
            if other_n<n or (other_n==n and other_error<err):n,err,diskfile=other_n,other_error,name
    if realjet is not None:
        assert Path(realjet).name==realjet
        n=read(ROOT/"real-jet-bounds"/realjet)["degree"];assert count<=n
        _,caps=real_jet_error(k,b,h,n,F(r),mode,realjet);err=max(caps)
    i=n*shard//count;j=n*(shard+1)//count
    print("panel",k,"cell",b,h,"nodes",n,"shard",i,j,"remainder",float(err),flush=True)
    folder=column_folder(k,n,mode,r,order,steps,b,h,mixed)
    sweep(k,n,i,j,mode,r,order,steps,str(b),str(h),compact,directed,mixed)
    if all((folder/f"{l:03}.json").exists() for l in range(n)):
        return measure(k,mode,n,r,order,steps,str(b),str(h),diskfile,realjet,mixed,quotient=n<13)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--odd-graph",action="store_true");p.add_argument("--directed",action="store_true")
    p.add_argument("--center");p.add_argument("--half");p.add_argument("--disk");p.add_argument("--real-jet");p.add_argument("--mixed",action="store_true")
    p.add_argument("--parts",type=int,default=1)
    opt=p.parse_args(sys.argv[9:])
    assert opt.parts>=1
    cells=[(opt.center,opt.half)]
    if opt.parts>1:
        assert opt.center is not None and opt.half is not None and opt.disk is not None
        b,h=F(opt.center),F(opt.half);width=h/opt.parts
        cells=[(str(b-h+(2*i+1)*width),str(width)) for i in range(opt.parts)]
    for center,half in cells:
        run(*map(int,sys.argv[1:3]),sys.argv[3],*map(int,sys.argv[4:8]),sys.argv[8],opt.odd_graph,opt.directed,center,half,opt.disk,opt.real_jet,opt.mixed)
