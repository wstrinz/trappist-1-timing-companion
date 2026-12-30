"""Choose proven mass disks for planar and normal derivatives, with the existing cover as fallback."""
from family_jacobian_sweep import grid_size,derivative_disk,available_wide
from complex_recenter import run as prove
from native_flow import *
import fcntl,os

def choose(k):
    source=ROOT/"domain-cover"/f"{k:02}.json";original=read(source);folder=ROOT/"derivative-cover"
    folder.mkdir(exist_ok=True);dst=folder/source.name
    with (folder/f".{k:02}.lock").open("a+b") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        failures=[];seen={}
        def trial(b,h,ratio,degree):
            R=h*ratio;eta=F("1e-5")
            tag="-".join(str(v).replace("/","_") for v in (k,b,R,eta,degree,24,4))
            name=f"centered-{tag}-scale-4.json";path=ROOT/"complex-domains"/name
            if name in seen:return seen[name]
            if not path.exists():
                try:prove(k,str(b),str(R),str(eta),degree,24,4,dilation=4)
                except ArithmeticError as exc:
                    failures.append(dict(file=name,reason=str(exc)));seen[name]=None;return None
            value=evaluate(b,h,name);seen[name]=value;return value
        def evaluate(b,h,name):
            fp,disk,R=derivative_disk(k,b,h,name)
            ns=[grid_size(disk,R/h,mode,"1e-13")[0] for mode in ("planar","normal")]
            return dict(center=str(b),halfwidth=str(h),file=name,sha=sha(fp),planar_nodes=ns[0],normal_nodes=ns[1])
        def cost(c):return 3*c["planar_nodes"]+c["normal_nodes"]
        if dst.exists():
            doc=read(dst);assert doc["canonical_cover"]==sha(source)
            current=doc["cells"]
            for c in current:assert sha(ROOT/"complex-domains"/c["file"])==c["sha"]
            for name in available_wide(k,F(0),F(1)):
                candidate=evaluate(F(0),F(1),name)
                if cost(candidate)<sum(map(cost,current)):current=[candidate]
            if current!=doc["cells"]:
                doc["cells"]=current;tmp=dst.with_suffix(f".{os.getpid()}.tmp")
                tmp.write_text(json.dumps(doc,indent=1));tmp.replace(dst)
            return current
        cells=[evaluate(F(c["center"]),F(c["halfwidth"]),c["file"]) for c in original["cells"]]
        original_cells=cells[:]
        for name in available_wide(k,F(0),F(1)):
            candidate=evaluate(F(0),F(1),name)
            if cost(candidate)<sum(map(cost,cells)):cells=[candidate]
        # The grid comparison uses measured relative solver costs only to
        # select among independent rigorous disks. Each ensuing proof checks
        # its own mass remainder, samples and final physical inequality.
        for ratio,degree in [(8,4),(4,4)]+([(4,5),(2,4)] if len(cells)>1 else []):
            if len(cells)==1 and cells[0]["planar_nodes"]<=15 and cells[0]["normal_nodes"]<=15:break
            x=trial(F(0),F(1),ratio,degree)
            if x and cost(x)<sum(map(cost,cells)):cells=[x];break
        if len(cells)>1:
            for i,c in enumerate(cells):
                x=trial(F(c["center"]),F(c["halfwidth"]),4,4)
                if x and cost(x)<cost(c):cells[i]=x
        edge=F(-1)
        for c in cells:
            b,h=F(c["center"]),F(c["halfwidth"]);assert b-h==edge;edge=b+h
        assert edge==1
        doc=dict(panel=k,canonical_cover=sha(source),cells=cells,original_counts=[[c["planar_nodes"],c["normal_nodes"]] for c in original_cells],
                 failures=failures,normalized_interval=["-1","1"])
        tmp=dst.with_suffix(f".{os.getpid()}.tmp");tmp.write_text(json.dumps(doc,indent=1));tmp.replace(dst)
        print("derivative panel",k,"original node counts",doc["original_counts"],"selected",[(c["planar_nodes"],c["normal_nodes"]) for c in cells],flush=True)
        return cells

if __name__=="__main__":
    for k in range(int(sys.argv[1]),int(sys.argv[2])):choose(k)
