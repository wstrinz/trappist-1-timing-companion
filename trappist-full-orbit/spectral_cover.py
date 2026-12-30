"""Collect signed seam polynomials on a gap-free real cover of each panel."""
from spectral_seam import *

def plan(k):
    source=ROOT/"domain-cover"/f"{k:02}.json";canonical=read(source)
    points=ROOT/"spectral-points"/canonical["polynomial"]
    def option(c,alternate):
        fp=ROOT/"complex-domains"/c["file"];assert sha(fp)==c["sha"]
        disk=read(fp);b,h=F(c["center"]),F(c["halfwidth"])
        outer=F(disk["outer"])-abs(b-F(disk["center"]));ratio=outer/h
        assert disk["panel"]==k and ratio>1 and disk["polynomial"]==canonical["polynomial"]
        assert disk["graph"]==sha(ROOT/"adm-3.graph") and disk["spatial_dimension"]==3
        assert disk["controls"]==sha(ROOT/"complex-controls.json")
        def nodes(n):return [F(round(cos(pi*j/(n-1))*2**32),2**32) for j in range(n)]
        if alternate:
            assert disk["scope"].startswith("Seam rows only on the entire complex disk")
            cap=max(A(v).abs_upper() for i,v in enumerate(disk["row_bounds"]) if i%3!=2)
            n=next((n for n in (25,29,33,37,41,49,61,73) if cap*a(remainder_factor(nodes(n),ratio))<a("1e-28")),None)
            if n is None:return None
        else:
            assert b==F(disk["center"])
            n=49 if ratio>=2 else 73
        tag="-".join(str(v).replace("/","_") for v in (k,b,h,n))
        name=f"{tag}-{c['sha'][:16]}.json" if alternate else f"{tag}.json"
        tape=ROOT/"spectral-seams"/name
        missing=0 if tape.exists() else sum(not (points/f"{k:02}-{s.numerator}_{s.denominator}.json").exists()
                                            for s in (b+h*z for z in nodes(n)))
        return fp,b,h,n,tape,alternate,missing
    original=[option(c,False) for c in canonical["cells"]]
    wide=ROOT/"derivative-cover"/source.name
    if k==71:return original
    key=lambda c:(c["sha"],c["center"],c["halfwidth"])
    original_cells={key(c) for c in canonical["cells"]}
    choices=[original]
    if wide.exists():
        record=read(wide);assert record["canonical_cover"]==sha(source)
        alternatives=[option(c,key(c) not in original_cells) for c in record["cells"]]
        if all(v is not None for v in alternatives):choices.append(alternatives)
    for fp in (ROOT/"complex-domains").glob(f"centered-{k}-0-*-scale-*.json"):
        disk=read(fp)
        if F(disk["outer"])<=1 or disk["spatial_dimension"]!=3:continue
        single=option(dict(file=fp.name,sha=sha(fp),center="0",halfwidth="1"),True)
        if single is not None:choices.append([single])
    return min(choices,key=lambda items:sum(v[-1] for v in items))

def sweep(first,stop):
    folder=ROOT/"signed-cover";folder.mkdir(exist_ok=True)
    for k in range(first,stop):
        source=ROOT/"domain-cover"/f"{k:02}.json";cover=read(source);dst=folder/source.name
        if dst.exists():
            saved=read(dst);assert saved["domain_sha"]==sha(source) and saved["polynomial"]==cover["polynomial"]
            assert all(sha(ROOT/"spectral-seams"/c["file"])==c["sha"] for c in saved["cells"])
            continue
        edge=F(-1);panels=[]
        for disk,b,h,n,tape,alternate,_ in plan(k):
            assert b-h==edge and h>0
            if not tape.exists():run(disk,str(h),n,str(b),tape.name if alternate else None)
            rec=read(tape);assert rec["disk_sha"]==sha(disk) and rec["sample_count"]==n and rec["panel"]==k
            assert list(map(F,rec["normalized_interval"]))==[b-h,b+h]
            panels.append(dict(file=tape.name,sha=sha(tape),center=str(b),halfwidth=str(h)));edge=b+h
        assert edge==1
        tmp=dst.with_suffix(f".{os.getpid()}.tmp")
        tmp.write_text(json.dumps(dict(panel=k,cells=panels,domain_sha=sha(source),
            polynomial=cover["polynomial"],normalized_interval=["-1","1"]),indent=1));tmp.replace(dst)
if __name__=="__main__":
    if sys.argv[1]=="plan":
        for k in map(int,sys.argv[2:]):
            for fp,b,h,n,tape,_,missing in plan(k):
                print("panel",k,"interval",b-h,b+h,"samples",n,"missing",missing,"disk",fp.name,flush=True)
    else:sweep(int(sys.argv[1]),int(sys.argv[2]))
