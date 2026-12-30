"""Run shared-mass physical derivative proofs on a disjoint batch of panels."""
from family_jacobian_sweep import run as cell_check,grid_size
from family_column_bound import derivative_disk,real_jet_error
from complex_recenter import run as prove_jet
from family_cell_centers import measure_center
from wide_derivative_cover import choose
from spectral_seam import *
from verify_record import covers_interval

def tolerance(mode):
    cyclic=read(ROOT/f"family-{mode}-cyclic-green.json")
    assert cyclic["resolvents"]==sha(ROOT/f"family-{mode}-resolvents.json")
    threshold=min(A(v["strict_error_threshold"]).lower() for v in cyclic["shifts"])
    if mode=="planar":
        green=read(ROOT/"family-green-104.json")
        assert green["ellipse"]==sha(ROOT/"family-inverse-p36-ellipse-2_1.json")
        gate=ROOT/"family-signed-residual-bound.json"
        if gate.exists():
            d=read(gate)
            if not d["missing_intervals"] and d["residual_fits_radius"]:
                assert d["green"]==sha(ROOT/"family-green-104.json") and d["polynomial"]==sha(ROOT/"family-polynomial.json")
                level=read(ROOT/"family-level-derivatives.json")
                room=a(d["strict_contraction_allowance"])-A(green["uniform_level_inverse"])*max(map(A,level["row_upper"]))
                if room>0:return min(threshold,room/A(green["uniform_inverse"]))*a("0.8")
        threshold=min(threshold,1/(2*A(green["uniform_inverse"])))
    return threshold/2

def existing(k,mode,b,h,limit):
    covered=[]
    for f in (ROOT/"family-columns").glob(f"{mode}-*/{k:02}/bound*.json"):
        d=read(f);l,u=map(F,d["normalized_interval"])
        if l<b+h and u>b-h and F(d["state_radius"])==F("1e-16") and A(d["uniform_error"])<limit:
            assert d["mode"]==mode and d["panel"]==k and d["polynomial"]==sha(ROOT/"family-polynomial.json")
            covered.append((l,u))
    return covers_interval(covered,b-h,b+h)

def candidate_cells(k,mode,budget,limit):
    for c in choose(k):
        b,h=F(c["center"]),F(c["halfwidth"]);filename=c["file"]
        _,disk,R=derivative_disk(k,b,h,filename)
        cost,_=grid_size(disk,R/h,mode,budget)
        count,jet=1,None
        def consider(path):
            nonlocal cost,count,jet
            record=read(path);n=record["degree"];outer=F(record["outer"])
            if n<5 or n>=cost or abs(b-F(record["center"]))+h>outer:return
            if record["spatial_dimension"] not in ((2,3) if mode=="planar" else (3,)):return
            if F(record["unknown_perturbation"])<=F("1e-16"):return
            _,caps=real_jet_error(k,b,h,n,F("1e-16"),mode,path.name)
            for parts in range(1,(cost-1)//n+1):
                if parts*n<cost and max(caps)/parts**n<limit*a("0.65"):
                    cost,count,jet=parts*n,parts,path.name
                    break
        for path in (ROOT/"real-jet-bounds").glob(f"centered-{k}-*.json"):
            consider(path)
        trials=((9,17),(11,17),(13,25))
        control=ROOT/"binary64-wide-column-controls.json"
        if mode=="planar" and cost>=17 and control.exists() and "normal" in read(control):
            if any(measure_center(k,b,h,mode,16,steps,True)<=limit/4 for steps in (32,40)):
                # A mixed matrix takes about 10 CPU seconds. The ninth
                # and eleventh real jets took about 110 and 195 seconds.
                trials=((9,25),(11,37),(13,45))
        for degree,minimum_cost in trials:
            if mode!="planar" or cost<minimum_cost:continue
            tag="-".join(str(v).replace("/","_") for v in (k,b,h,F("1e-6"),degree,16,4))
            path=ROOT/"real-jet-bounds"/f"centered-{tag}-scale-8.json"
            if not path.exists():
                try:path=prove_jet(k,str(b),str(h),"1e-6",degree,16,4,real_parameter=True,dilation=8)
                except ArithmeticError as exc:print("real mass derivative trial",k,b,h,str(exc),flush=True)
            if path.exists():consider(path)
        for i in range(count):
            half=h/count
            yield b-h+(2*i+1)*half,half,filename,jet

def run(first,stop,mode):
    if mode=="both":
        for k in range(first,stop):
            for block in ("planar","normal"):run(k,k+1,block)
        return
    assert 0<=first<stop<=72 and mode in ("planar","normal")
    compact=mode=="normal"
    settings=[(10,20,False),(12,24,False),(14,32,False)] if compact else [(16,32,False),(16,40,False),(20,48,False)]
    control=ROOT/"binary64-wide-column-controls.json"
    if control.exists() and "normal" in read(control):
        settings=[(p,s,True) for p,s,_ in settings[:2]]+settings
    limit=tolerance(mode)
    budget="1e-7" if compact else "8e-13"
    assert a(budget)<limit/4
    for k in range(first,stop):
        if existing(k,mode,F(0),F(1),limit):continue
        for b,h,disk,jet in candidate_cells(k,mode,budget,limit):
            if existing(k,mode,b,h,limit):continue
            for p,s,mixed in settings:
                last=(p,s,mixed)==settings[-1]
                # The midpoint tape is reused in the odd interpolation grid.
                # Only the measured error on the whole cell certifies the panel.
                if not last and measure_center(k,b,h,mode,p,s,mixed)>limit/4:continue
                result=cell_check(k,0,mode,p,s,0,1,"1e-13" if last else budget,
                                  compact,not (compact or mixed),str(b),str(h),disk,None if last else jet,mixed)
                assert result is not None
                if A(read(result)["uniform_error"])<limit:break
            else:
                print("measured panel exceeds uniform target",k,mode,b,h,result,flush=True)

if __name__=="__main__":run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
