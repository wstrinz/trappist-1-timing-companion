"""Check published mass coverage and physical inequalities using exact rationals."""
from functools import lru_cache
import sys
from verify_record import F,bounds,digest,load,load_pinned,root
from family_power_bounds import geometry,slab_power

def upper(value):return bounds(value)[1]

def ordered_cells(cells):
    edge=F(-1)
    assert cells
    for cell in cells:
        left,right=map(F,cell["interval"])
        assert left==edge and left<right<=1
        edge=right
    assert edge==1

def run(require_full=False):
    if not __debug__:raise RuntimeError("Record verification requires Python assertions")
    polyfile=root/"family-polynomial.json";poly=load(polyfile);pin=digest(polyfile)
    chartfile=root.parent/"trappist-mass-continuation/inputs/chart35-proposal.json"
    chart=load(chartfile);center=F(chart["masses"][2]);step=F(poly["parameter_size"])
    assert digest(chartfile)==load(root/"inputs/score36.json")["chart"]
    assert (center-step,center+step)==(F("0.000013063"),F("0.000013083"))
    ar=root/"family-anchor.json";anchor=load(ar);r=F(anchor["shooting_radius"])
    lf=root/"family-levels.json";levels=load(lf);nom=root/"tight-nominal-root.json"
    assert anchor["polynomial"]==levels["polynomial"]==pin and anchor["levels"]==digest(lf)
    nominal_root=load_pinned(nom,anchor["root"])
    nominal_tape=load_pinned(root/"tight-nominal"/nominal_root["tape"],nominal_root["tape_sha"])
    assert nominal_root["state"]==nominal_tape["predictor"] and nominal_root["period"]==nominal_tape["period"]
    assert bounds(nominal_root["contraction"])[1]<1 and nominal_root["radius"]==nominal_tape["distance"]
    exact={int(i):F(x) for i,x in nominal_tape["exact_entrance_anchors"].items()}
    phases={int(i):F(x) for i,x in poly["exact_phase"].items()}
    assert phases=={1:F(0),5:F(chart["phase_y_d"])} and all(exact[i]==v for i,v in phases.items())
    reference=[F(x) for row in nominal_root["state"] for x in row]+[F(nominal_root["period"]),F(0)]
    predictor=list(map(F,poly["coefficients"][0]))
    assert len(reference)==len(predictor)==chart["panels"]*28+2 and chart["panels"]==72
    for i,v in exact.items():reference[i]=v
    for i,v in phases.items():
        assert all(F(row[i])==0 for row in poly["coefficients"][1:])
        predictor[i]=v
    distance=max(abs(x-y) for x,y in zip(reference,predictor))+max(map(abs,bounds(nominal_root["radius"])))
    assert distance==F(anchor["nominal_distance_upper"])<r
    assert levels["normalized_interval"]==["-1","1"] and levels["nominal_tape"]==nominal_root["tape_sha"]
    assert levels["phase"]==[1,5] and levels["omitted"]==[15,17]
    assert levels["target_levels"]==nominal_root["level_intervals"] and F(anchor["closing_segment_radius"])<F(levels["minor_allowance"])
    for field in ("minor_on_32_equal_cells","phase_minor_on_32_equal_cells"):
        assert len(levels[field])==32 and all(u<0 or l>0 for l,u in map(bounds,levels[field]))
    residual=load(root/"family-signed-residual-bound.json")
    assert residual["polynomial"]==pin and residual["panels"]==72 and residual["levels"] and not residual["missing_intervals"]
    ordered_cells(residual["cells"])
    forcing={};sources={}
    @lru_cache(maxsize=None)
    def signed_interval(k,cover_pin,seam_pin):
        cover=load_pinned(root/"signed-cover"/f"{k:02}.json",cover_pin)
        assert cover["panel"]==k and cover["polynomial"]==pin
        matches=[cell for cell in cover["cells"] if cell["sha"]==seam_pin]
        assert len(matches)==1
        seam=load_pinned(root/"spectral-seams"/matches[0]["file"],seam_pin)
        assert seam["panel"]==k and len(seam["row_upper"])==28
        return tuple(map(F,seam["normalized_interval"]))
    for c in residual["cells"]:
        f=root/c["source"];record=load_pinned(f,c["sha"])
        assert len(record["node_pins"])==record["N"]+1 and record["N"]>=2
        l,h=map(F,c["interval"]);a,b=map(F,record["normalized_interval"]);assert a<=l<h<=b
        assert record["panels"]==list(range(72)) and record["levels"]
        assert len(record["sources"])==73 and record["sources"][-1]==[72,digest(lf)]
        for k,source in enumerate(record["sources"][:-1]):
            assert source[0]==k
            left,right=signed_interval(*source);assert left<=a<b<=right
        forcing[c["sha"]]=F(c["physical_defect_upper"])
        sources[c["sha"]]=(f,record)
    Y=max(forcing.values())
    assert Y==F(residual["uniform_full_range_upper"])<r
    assert F(residual["strict_contraction_allowance"])==1-Y/r
    gf=root/"family-green-104.json";green=load(gf);closefile=root/"closing-green.json"
    B=upper(green["uniform_inverse"]);close=upper(load(closefile)["close"])
    grad=root/"family-level-derivatives.json";rows=load(grad)
    assert rows["normalized_interval"]==["-1","1"] and rows["polynomial"]==pin and F(rows["radius"])==r
    level=upper(green["uniform_level_inverse"])*max(map(upper,rows["row_upper"]))
    assert residual["green"]==digest(gf) and residual["closing_green"]==digest(closefile)
    files={digest(p):p for p in (root/"family-columns").glob("*/??/bound*.json")}
    @lru_cache(maxsize=None)
    def panel(proof):
        f=files[proof];d=load(f)
        assert d["polynomial"]==pin and F(d["state_radius"])==r
        assert len(d["row_error"])=={"planar":28,"normal":14}[d["mode"]]
        return d["panel"],d["mode"],tuple(map(F,d["normalized_interval"])),max(map(upper,d["row_error"]))
    def errors(mode,interval,chosen):
        left,right=map(F,interval);result=[F(0)]*72
        for k,proof in chosen.items():
            j,m,(l,h),e=panel(proof)
            assert j==int(k) and 0<=j<72 and m==mode and l<=left<right<=h and e>=0
            result[j]=e
        return result
    data={}
    for mode in ("planar","normal"):
        sf=root/f"family-{mode}-segments.json";seg=load(sf)
        cf=root/f"family-{mode}-cyclic-green.json";cyc=load(cf)
        rf=root/f"family-{mode}-resolvents.json";gains=root/f"family-{mode}-terminal-gains.json"
        g=load(gains);assert g["segments"]==cyc["segments"]==digest(sf) and cyc["resolvents"]==digest(rf)
        R={x["shift"]:upper(x["inverse_cap"]) for x in load(rf)["shifts"] if x["certified"] and upper(x["defect"])<1}
        assert set(R)==({1} if mode=="planar" else {-1,1})
        S=list(map(upper,g["terminal_gains"]));assert len(S)==72 and S[-1]>=1
        data[mode]=(seg,dict(cyc,terminal_gains=S,return_inverse_upper=R))
    inside=upper(data["planar"][0]["largest_segment"])
    gains=[close*s+(inside if k<71 else 0) for k,s in enumerate(data["planar"][1]["terminal_gains"])]
    def shooting_size(e):
        assert len(e)==72 and min(e)>=0
        return min(B*t+sum(g*max(F(0),x-t) for x,g in zip(e,gains)) for t in {F(0),*e})
    def contraction(e):return level+shooting_size(e)
    for proof,(f,rec) in sources.items():
        assert rec["ellipse"]==residual["ellipse"] and rec["green"]==digest(gf)
        samples=[]
        for i,node in enumerate(rec["node_pins"]):
            tape=f.parent/f"{i:03}.json";t=load_pinned(tape,node)
            assert t["index"]==i and t["N"]==rec["N"]
            assert (t["sources"],t["ellipse"],t["green"])==(rec["sources"],rec["ellipse"],rec["green"])
            samples.append(upper(t["value"]))
        tail=upper(rec["tail"]);leb=upper(rec["interpolation_norm"])
        midpoint=max(upper(rec["model_midpoint_action"]),leb*(max(samples)+tail)+tail)
        y=midpoint+shooting_size(list(map(upper,rec["individual_seam_remainders"])))
        y+=upper(green["uniform_level_inverse"])*upper(rec["level_remainder"])
        assert y==forcing[proof]
    def shifts(mode,e):
        seg,cyc=data[mode];peak=max(e);S=cyc["terminal_gains"]
        terminal=min(peak*upper(seg["terminal_forcing"]),sum(x*s for x,s in zip(e,S)))
        direct=upper(seg["largest_segment"])*sum(e[:-1]);pref=max(F(1),upper(seg["prefix"]))
        return {s:min(peak*upper(t["inverse_norm"]),direct+pref*cyc["return_inverse_upper"][s]*terminal)
                for t in cyc["shifts"] for s in [t["shift"]]}
    shooting=load(root/"family-shooting-derivative-budget.json")
    assert shooting["polynomial"]==pin and shooting["green"]==digest(gf) and shooting["levels"]==digest(grad)
    ordered_cells(shooting["cells"])
    for c in shooting["cells"]:
        assert contraction(errors("planar",c["interval"],c["panels"]))==F(c["known_derivative_contribution"])
    for mode in data:
        budget=load(root/f"family-{mode}-shift-budget.json")
        assert budget["polynomial"]==pin and budget["cyclic"]==digest(root/f"family-{mode}-cyclic-green.json")
        for c in budget["cells"]:
            check=shifts(mode,errors(mode,c["interval"],c["panel_bounds"]))
            assert check=={int(s):F(v) for s,v in c["known_shift_error"].items()}
    path=root/"full-range-certificate.json"
    if not path.exists():
        print("Signed full-range residual, fixed levels, both minors and measured derivative contributions verified.")
        if require_full:raise SystemExit("Full-range orbit certificate is pending.")
        return
    d=load(path);cells=d["cells"];ordered_cells(cells)
    existence=load(root/"family-existence-certificate.json")
    assert tuple(map(F,existence["mass_interval"]))==(center-step,center+step)
    assert existence["polynomial"]==pin and existence["anchor"]==digest(ar) and existence["joins"]==d["joins"]
    assert existence["shooting_parameters"]==d["shooting_parameters"]
    for e,c in zip(existence["cells"],cells,strict=True):
        assert all(e[key]==c[key] for key in ("interval","q","Y","slack","forcing"))
        assert e["planar_derivative_bounds"]==c["derivative_bounds"]["planar"]
    assert d["polynomial"]==pin and d["anchor"]==digest(ar) and d["chart"]==digest(chartfile) and d["panels"]==72
    assert d["reference_masses"]==chart["masses"] and d["adm_lambda"]==chart["lambda_reference"]
    assert tuple(map(F,d["mass_interval"]))==(center-step,center+step)
    assert F(d["radius"])==r and d["nominal_certificate"]==digest(root/"regional-certificate.json")
    nominal=load(root/"regional-certificate.json");metric=root/nominal["metric_file"]
    assert F(nominal["mass_center"])==center and F(nominal["mass_halfwidth"])>0
    assert digest(metric)==nominal["metric_certificate"] and digest(root/nominal["root_file"])==nominal["root_certificate"]
    assert all(bounds(load(metric)["trials"][-1][key])[0]>0 for key in ("planar_floor","vertical_floor"))
    assert d["normalized_edges"]==[cells[0]["interval"][0]]+[c["interval"][1] for c in cells]
    assert d["green"]==digest(gf) and d["levels"]==digest(grad) and d["closing_green"]==digest(closefile)
    scale,nf=geometry(chart,poly,anchor);distances=[];powers={m:[] for m in data}
    @lru_cache(maxsize=None)
    def check_tapes(proof):
        f=files[proof];rec=load(f)
        if "disk_file" in rec:assert rec["disk"]==digest(root/"complex-domains"/rec["disk_file"])
        if "real_jet_file" in rec:assert rec["real_jet"]==digest(root/"real-jet-bounds"/rec["real_jet_file"])
        for i,p in enumerate(rec["tapes"]):assert p==digest(f.parent/f"{i:03}.json")
    for c in cells:
        E={}
        for m in data:
            selected=c["derivative_bounds"][m];assert len(selected)==72
            for proof in selected:check_tapes(proof)
            E[m]=errors(m,c["interval"],dict(enumerate(selected)))
            assert F(c["maximum_panel_errors"][m])==max(E[m])
        q=contraction(E["planar"]);y=forcing[c["forcing"]]
        l,h=map(F,c["interval"])
        assert any(F(v["interval"][0])<=l<h<=F(v["interval"][1]) and v["sha"]==c["forcing"] for v in residual["cells"])
        assert (q,y)==(F(c["q"]),F(c["Y"])) and F(c["slack"])==(1-q)*r-y>0
        distances.append(y/(1-q))
        for m,(seg,cyc) in data.items():
            signs=shifts(m,E[m]);assert max(signs.values())<1
            assert signs=={int(s):F(v) for s,v in c["shifted_neumann_upper"][m].items()}
            assert d["shifted"][m]==digest(root/f"family-{m}-cyclic-green.json")
            assert d["terminal_gains"][m]==digest(root/f"family-{m}-terminal-gains.json")
            proof=slab_power(m,scale,nf,seg,cyc,E[m],min(B,close),q)
            assert proof==c["reduced_powers"][m] and proof["dimension"]=={"planar":24,"normal":12}[m]
            powers[m].append(F(proof["euclidean_power_upper"]))
    assert len(d["joins"])==len(cells)-1
    for i,j in enumerate(d["joins"]):
        s=F(cells[i]["interval"][1]);assert s==F(j["normalized_mass"]) and center+step*s==F(j["mass"])
        assert distances[i]==F(j["left_distance_upper"])<r and distances[i+1]==F(j["right_distance_upper"])<r
        assert F(j["common_uniqueness_radius"])==r
    assert all(max(v)==F(d["uniform_euclidean_power_upper"][m]) for m,v in powers.items())
    for name,index in (("period",-2),("extra_closing_rotation_radians",-1)):
        coeff=[F(row[index]) for row in poly["coefficients"]];reported=d["shooting_parameters"][name]
        global_lo,global_hi=map(F,reported["entire_branch"])
        monotone=abs(coeff[1])>sum(i*abs(v) for i,v in enumerate(coeff) if i>=2)
        for i,(cell,err) in enumerate(zip(cells,distances)):
            if not monotone:
                tail=sum(map(abs,coeff[1:]))
                assert global_lo<=coeff[0]-tail-err and coeff[0]+tail+err<=global_hi
            for j,s in enumerate(map(F,cell["interval"])):
                value=F(0)
                for c in reversed(coeff):value=value*s+c
                assert global_lo<=value-err<=value+err<=global_hi
                if (i,j)==(0,0) or (i,j)==(len(cells)-1,1):
                    key="lower_mass" if j==0 else "upper_mass"
                    assert list(map(F,reported[key]))==[value-err,value+err]
        left=list(map(F,reported["lower_mass"]));right=list(map(F,reported["upper_mass"]))
        assert left[1]<right[0] or right[1]<left[0]
        if name=="period":assert global_lo>0
    print("Full mass interval verified on",len(cells),"closed cells with",len(d["joins"]),"branch joins.")

if __name__=="__main__":
    if sys.argv[1:] not in ([],["--require-full"]):raise SystemExit("usage: audit_family_record.py [--require-full]")
    run(bool(sys.argv[1:]))
