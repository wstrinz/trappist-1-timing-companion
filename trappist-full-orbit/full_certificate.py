"""Join the physical existence, branch-identification and stability inequalities."""
from verify_record import root,load,digest,bounds,F,signed_domains,nodal_cheb_norm,real_interpolation_factor
from family_power_bounds import geometry,slab_power,shift_error_budget
from verify_record import mixed_solver_control,monomial_remainder_bounds,covers_interval,load_with_digest,load_pinned
from math import cos,pi
import json
import os
import sys

def hi(v):return bounds(v)[1]
def lo(v):return bounds(v)[0]

def mass_grid(n,anchors=()):
    scale=2**32
    nodes=[F(round(cos(pi*j/(n-1))*scale),scale) for j in range(n)]
    if anchors and (n-1)%12==0:nodes[::(n-1)//12]=anchors
    assert n>=3 and len(set(nodes))==n and nodes[0]==1 and nodes[-1]==-1
    return nodes

def panel_bounds(family,mode,l,h):
    selected={}
    for (m,k,p,q),value in family.items():
        if m==mode and p<=l and h<=q and (k not in selected or value<selected[k]):
            selected[k]=value
    return selected

def best_panels(family,mode,l,h):
    selected=panel_bounds(family,mode,l,h)
    return [selected[k] for k in sorted(selected)]

def shooting_seam_bound(errors,B,gains):
    assert len(errors)==72 and min(errors)>=0
    if gains is None:return B*max(errors)
    assert len(gains)==72 and min(gains)>=0
    # Split each input into a part of norm <= t and an excess. The global
    # inverse acts on the first parts jointly. An individual Green column
    # block acts on each excess. The bound is piecewise linear in t.
    return min(B*t+sum(g*(e-t) for g,e in zip(gains,errors) if e>t)
               for t in {F(0),*errors})

def anchored_component(cells):
    groups=[]
    for cell in sorted(cells,key=lambda c:F(c["interval"][0])):
        if groups and F(groups[-1][-1]["interval"][1])==F(cell["interval"][0]):
            groups[-1].append(cell)
        else:groups.append([cell])
    return next((g for g in groups if F(g[0]["interval"][0])<=0<=F(g[-1]["interval"][1])),[])

def branch_joins(cells,r,mass_center,mass_step):
    """Enclose both neighboring roots in the same shooting ball at each shared mass."""
    joins=[]
    for left,right in zip(cells,cells[1:]):
        s=F(left["interval"][1]);assert s==F(right["interval"][0])
        radii=[]
        for cell in (left,right):
            q,Y=F(cell["q"]),F(cell["Y"])
            assert 0<=q<1 and 0<=Y<(1-q)*r
            radii.append(Y/(1-q))
        # The parent record pins one polynomial center and one shooting inverse
        # for both closed cells. Uniqueness in their common radius-r ball at s
        # identifies the two fixed points, even with different slab estimates.
        joins.append(dict(normalized_mass=str(s),mass=str(mass_center+mass_step*s),
                          left_distance_upper=str(radii[0]),right_distance_upper=str(radii[1]),
                          common_uniqueness_radius=str(r)))
    return joins

def shooting_parameter_ranges(poly,cells):
    """Bound the period and extra closing angle on an established branch."""
    result={}
    for name,index in (("period",-2),("extra_closing_rotation_radians",-1)):
        coeff=[F(row[index]) for row in poly["coefficients"]]
        def value(s):return sum(c*s**i for i,c in enumerate(coeff))
        derivative_tail=sum(i*abs(v) for i,v in enumerate(coeff) if i>=2)
        monotone=abs(coeff[1])>derivative_tail
        intervals=[];ends=[]
        for cell in cells:
            a,b=map(F,cell["interval"]);error=F(cell["Y"])/(1-F(cell["q"]))
            left,right=value(a),value(b)
            if monotone:low,high=sorted((left,right))
            else:
                tail=sum(map(abs,coeff[1:]));low,high=coeff[0]-tail,coeff[0]+tail
            intervals.append((low-error,high+error))
            ends.append(((left-error,left+error),(right-error,right+error)))
        result[name]=dict(lower_mass=list(map(str,ends[0][0])),upper_mass=list(map(str,ends[-1][1])),
                          entire_branch=[str(min(v[0] for v in intervals)),str(max(v[1] for v in intervals))])
    return result

def save(record,path):
    tmp=path.with_suffix(f".{os.getpid()}.tmp");tmp.write_text(json.dumps(record,indent=2));tmp.replace(path)

def shift_inputs(mode,f,models):
    d=load(f);sf=root/f"family-{mode}-segments.json";rf=root/f"family-{mode}-resolvents.json"
    seg=load(sf);res=load(rf)
    assert d["segments"]==digest(sf) and d["resolvents"]==digest(rf)
    assert seg["models"]==res["models"]==models and all(v["certified"] and hi(v["defect"])<1 for v in res["shifts"])
    expected=[1] if mode=="planar" else [-1,1]
    assert sorted(v["shift"] for v in d["shifts"])==sorted(v["shift"] for v in res["shifts"])==expected
    d["return_inverse_upper"]={v["shift"]:hi(v["inverse_cap"]) for v in res["shifts"]}
    gp=root/f"family-{mode}-terminal-gains.json"
    if gp.exists():
        g=load(gp)
        assert g["segments"]==digest(sf) and g["models"]==models and g["normalized_interval"]==["-1","1"]
        assert g["degree"]==seg["degree"] and len(g["terminal_gains"])==72
        d["terminal_gains"]=list(map(hi,g["terminal_gains"]));d["gains_file"]=digest(gp)
    return seg,d

def shift_progress(family,edges,mode,seg,d,poly,r,cyclic_file):
    records=[]
    for l,h in zip(edges,edges[1:]):
        selected=panel_bounds(family,mode,l,h)
        if not selected:continue
        errors=[selected[k][0] if k in selected else F(0) for k in range(72)]
        unknown=[F(int(k not in selected)) for k in range(72)]
        _,_,known=shift_error_budget(seg,d,errors)
        _,_,unit=shift_error_budget(seg,d,unknown)
        allowance={s:str((1-known[s])/u) for s,u in unit.items() if u>0 and known[s]<1}
        records.append(dict(interval=list(map(str,(l,h))),panel_bounds={k:t[1] for k,t in selected.items()},
                            known_shift_error={s:str(v) for s,v in known.items()},remaining_uniform_error=allowance))
    if records:
        save(dict(mode=mode,polynomial=poly,shooting_radius=str(r),cyclic=digest(cyclic_file),
                  terminal_gains=d.get("gains_file"),cells=records,
                  scope="Each unmeasured panel must lie strictly below the remaining allowance for each shift."),
             root/f"family-{mode}-shift-budget.json")

def physical_witness(d,remainder,radius):
    sample=d.get("largest_sampled_midpoint_witness")
    if sample is None:return None
    i=sample["index"];N=d["N"];assert 0<=i<=N
    l,h=map(F,d["normalized_interval"])
    low,high=bounds(sample["signed_newton_step"])
    low-=remainder;high+=remainder
    floor=max(F(0),low,-high)
    if floor<=radius:return None
    return dict(normalized_mass_formula="center + halfwidth * cos(pi * index / N)",
                center=str((l+h)/2),halfwidth=str((h-l)/2),index=i,N=N,
                panel=sample["panel"],coordinate=sample["coordinate"],
                signed_physical_step=list(map(str,(low,high))),absolute_lower=str(floor),radius=str(radius))

def join_residuals(forces,files,r,source):
    if not forces:return
    edges=sorted({F(-1),F(1),*(x for interval in forces for x in interval)})
    rows=[];missing=[]
    for a,b in zip(edges,edges[1:]):
        choices=[v for (l,h),v in forces.items() if l<=a and b<=h]
        if not choices:
            missing.append(list(map(str,(a,b))));continue
        y,pin=min(choices)
        rows.append(dict(interval=list(map(str,(a,b))),physical_defect_upper=str(y),source=files[pin],sha=pin))
    out=dict(source,panels=72,levels=True,shooting_radius=str(r),cells=rows,missing_intervals=missing)
    if not missing:
        maximum=max(F(c["physical_defect_upper"]) for c in rows)
        out.update(uniform_full_range_upper=str(maximum),strict_contraction_allowance=str(1-maximum/r),
                   residual_fits_radius=maximum<r)
        print("full-range 72-panel signed correction",float(maximum),"derivative norm must be below",float(1-maximum/r))
    save(out,root/"family-signed-residual-bound.json")
    return out

def run(targets=None):
    if not __debug__:raise RuntimeError("Certificate replay requires Python assertions")
    poly=digest(root/"family-polynomial.json")
    anchors=list(map(F,load(root/"family-polynomial.json")["nodes"]))
    assert anchors==[F(load(root/"family-nodes"/f"{i:02}.json")["normalized_mass"]) for i in range(13)]
    native=root/"native-controls.json";native_pin=digest(native);native_doc=load(native)
    assert native_doc["graph"]==digest(root/"adm-2.graph") and native_doc["source"]==digest(root/"interval_flow.cpp")
    score=load(root/"inputs/score36.json");chartpath=root.parent/"trappist-mass-continuation"/"inputs/chart35-proposal.json"
    chart=load(chartpath);center=F(chart["masses"][2]);step=F(load(root/"family-polynomial.json")["parameter_size"])
    assert digest(chartpath)==score["chart"] and (center-step,center+step)==(F("0.000013063"),F("0.000013083"))
    models={mode:[digest(root/folder/f"{i:02}.json") for i in range(13)]
            for mode,folder in (("planar","node-models"),("normal","normal-models"))}
    anchorfile=root/"family-anchor.json";anchor=load(anchorfile);r=F(anchor["shooting_radius"])
    levelfile=root/"family-levels.json";levels=load(levelfile)
    assert anchor["polynomial"]==poly and anchor["levels"]==digest(levelfile)
    assert anchor["root"]==digest(root/"tight-nominal-root.json") and anchor["closing"]==digest(root/"signed-cover/71.json")
    assert F(anchor["nominal_distance_upper"])<r and F(anchor["closing_segment_radius"])<F(levels["minor_allowance"])
    assert all(lo(x)>0 or hi(x)<0 for field in ("minor_on_32_equal_cells","phase_minor_on_32_equal_cells") for x in levels[field])
    regional=root/"regional-certificate.json";reg=load(regional);metric=root/reg["metric_file"]
    assert reg["metric_certificate"]==digest(metric) and reg["root_certificate"]==digest(root/reg["root_file"])
    assert min(lo(load(metric)["trials"][-1][s]) for s in ("planar_floor","vertical_floor"))>0
    disks={};edges=set();signed={}
    for k in range(72):
        p=root/"domain-cover"/f"{k:02}.json";d=load(p);last=F(-1)
        assert d["panel"]==k and d["polynomial"]==poly
        for cell in d["cells"]:
            b,h=F(cell["center"]),F(cell["halfwidth"]);assert b-h==last and h>0;last=b+h
            fp=root/"complex-domains"/cell["file"];disk=load(fp)
            assert digest(fp)==cell["sha"] and disk["polynomial"]==poly and disk["controls"]==digest(root/"complex-controls.json")
            assert disk["graph"]==digest(root/"adm-3.graph") and disk["spatial_dimension"]==3 and disk["panel"]==k
            assert F(disk["center"])==b and F(disk["outer"])>h and F(disk["unknown_perturbation"])>r
            edges.update([b-h,b+h]);disks[(k,b-h,b+h)]=cell["sha"]
        assert last==1
        p2=root/"signed-cover"/p.name
        if p2.exists():
            for b,h,cell,v in signed_domains(k,p,p2):
                edges.update((b-h,b+h))
                assert len(v["points"])==v["sample_count"]==len(v["signed_chebyshev"])
                for z,(name,pin) in zip(mass_grid(v["sample_count"]),v["points"]):
                    s=b+h*z;assert name==f"{k:02}-{s.numerator}_{s.denominator}.json"
                    fp=root/"spectral-points"/poly/name;point=load_pinned(fp,pin)
                    assert (point["panel"],F(point["normalized_mass"]),point["polynomial"],point["native"])==(k,s,poly,native_pin)
                    assert len(point["signed"])==28
                signed[k,b-h,b+h]=[k,digest(p2),cell["sha"]]
    family={};control=digest(root/"column-controls.json")
    for f in (root/"family-columns").glob("*/??/bound*.json"):
        g,bound_pin=load_with_digest(f);mode=g["mode"];k=g["panel"];l,h=map(F,g["normalized_interval"])
        if F(g["state_radius"])!=r:continue
        assert -1<=l<h<=1 and g["models"]==models[mode] and g["polynomial"]==poly and 0<=k<72
        if "disk_file" in g:
            fp=root/"complex-domains"/g["disk_file"];disk=load(fp);assert digest(fp)==g["disk"] and disk["panel"]==k
            assert disk["graph"]==digest(root/"adm-3.graph") and disk["controls"]==digest(root/"complex-controls.json")
            assert disk["polynomial"]==poly and F(disk["unknown_perturbation"])>r and disk["spatial_dimension"]==3
            assert disk["scope"].startswith("Seam rows only on the entire complex disk")
            effective=F(disk["outer"])-abs(F(disk["center"])-(h+l)/2)
            assert effective==F(g["effective_disk_radius"]) and effective>(h-l)/2
        else:assert g["disk"]==disks[k,l,h]
        edges.update((l,h))
        assert len(g["row_error"])==(28 if mode=="planar" else 14) and len(g["tapes"])>=5
        if len(g["tapes"])<13:
            tails=g["model_interpolation_remainder"];assert len(tails)==len(g["row_error"])
            assert all(0<=hi(v)<=hi(w) for v,w in zip(tails,g["row_error"]))
        abscissae=mass_grid(len(g["tapes"]),anchors)
        if "model_monomial_remainder_bounds" in g:
            assert tuple(map(F,g["model_monomial_remainder_bounds"]))==monomial_remainder_bounds(tuple(abscissae),12)
        if "real_jet_file" in g:
            jp=root/"real-jet-bounds"/g["real_jet_file"];jet=load(jp);n=len(abscissae)
            assert digest(jp)==g["real_jet"] and jet["degree"]==n and jet["panel"]==k
            assert jet["scope"]=="Real mass cell and independent complex shooting perturbations"
            dim=jet["spatial_dimension"]
            assert (dim==3 or (dim==2 and mode=="planar")) and jet["controls"]==digest(root/"complex-controls.json")
            assert jet["polynomial"]==poly and jet["graph"]==digest(root/f"adm-{dim}.graph")
            assert len(jet["highest_residual_coefficient"])==14*dim
            half=(h-l)/2;R=F(jet["outer"]);eta=F(jet["unknown_perturbation"])
            assert abs(F(jet["center"])-(h+l)/2)+half<=R and eta>r and "disk_file" in g
            factor=nodal_cheb_norm(tuple(abscissae))*(half/R)**n/(eta-r)
            complex_factor=real_interpolation_factor(tuple(abscissae),effective/half)/(F(disk["unknown_perturbation"])-r)
            indices=[i for i in range(42) if (i%3!=2)==(mode=="planar")]
            assert len(g["real_interpolation_error"])==len(indices)
            for j,(i,t,w) in enumerate(zip(indices,g["real_interpolation_error"],g["row_error"])):
                actual=factor*hi(jet["highest_residual_coefficient"][i if dim==3 else j])
                assert hi(t)>=actual and hi(w)>=min(actual,complex_factor*hi(disk["row_bounds"][i]))
        for j,pin in enumerate(g["tapes"]):
            p=f.parent/f"{j:03}.json";t=load_pinned(p,pin)
            assert t["panel"]==k and t["index"]==j and t["controls"]==control and t["polynomial"]==poly
            assert t["n"]==len(g["tapes"]) and t["mode"]==mode and F(t["state_radius"])==r
            assert F(t["normalized_mass"])==(h+l)/2+(h-l)*abscissae[j]/2
            cols,dim=(30,28) if mode=="planar" else (14,14)
            assert len(t["columns"])==cols and all(len(col)==dim for col in t["columns"])
            assert ("mixed_control" in t)==("-mixed" in f.parent.parent.name)
            if "mixed_control" in t:assert t["mixed_control"]==mixed_solver_control()
            if "directed_control" in t:assert t["directed_control"]==digest(root/"directed-arithmetic-controls.json")
            if "odd_graph_control" in t:assert mode=="normal" and t["odd_graph_control"]==digest(root/"odd-graph-controls.json")
        value=max(map(hi,g["row_error"]));key=(mode,k,l,h)
        if key not in family or value<family[key][0]:family[key]=(value,bound_pin)
    pre=root/"family-green-104.json";grad=root/"family-level-derivatives.json"
    cyclic={mode:root/f"family-{mode}-cyclic-green.json" for mode in models}
    prerequisites=[f for f in [pre,grad,*cyclic.values()] if not f.exists()]
    physical={mode:[[(a,b) for m,j,a,b in family if m==mode and j==k] for k in range(72)] for mode in models}
    print("full mass coverage on physical panels",*[f"{m} {sum(covers_interval(v,-1,1) for v in sets)}/72" for m,sets in physical.items()])
    print("covered original derivative cells",*[f"{mode} {sum(covers_interval(physical[mode][k],l,h) for k,l,h in disks)}/{len(disks)}" for mode in models],
          "signed original cells",sum(any(j==k and a<=l and h<=b for j,a,b in signed) for k,l,h in disks),"/",len(disks))
    tolerances={};segment_data={};shift_data={}
    for mode,f in cyclic.items():
        if f in prerequisites:continue
        seg,d=shift_inputs(mode,f,models[mode]);segment_data[mode]=seg;shift_data[mode]=d
        tolerances[mode]=min(lo(v["strict_error_threshold"]) for v in d["shifts"])
        shift_progress(family,sorted(edges),mode,seg,d,poly,r,f)
    if prerequisites:
        print("awaiting",", ".join(f.name for f in prerequisites))
        if pre in prerequisites or grad in prerequisites:return
    gr=load(pre);level=load(grad)
    assert level["models"]==models["planar"] and level["polynomial"]==poly and F(level["radius"])==r
    ellipse=root/"family-inverse-p36-ellipse-2_1.json";assert gr["ellipse"]==digest(ellipse) and load(ellipse)["samples"]==models["planar"]
    assert all(digest(root/"green-samples"/str(gr["N"])/f"{i:03}.json")==pin for i,pin in enumerate(gr["sample_hashes"]))
    assert len(gr["sample_hashes"])==gr["N"]+1
    B,Bl=hi(gr["uniform_inverse"]),hi(gr["uniform_level_inverse"])
    shooting_gains=None;closing_path=root/"closing-green.json";terminal_bordered_norm=B
    if "terminal_gains" in shift_data.get("planar",{}) and closing_path.exists():
        closing=load(closing_path);assert closing["ellipse"]==gr["ellipse"]
        assert len(closing["samples"])==closing["N"]+1
        cf=root/"closing-green"/str(closing["N"])
        assert all(digest(cf/f"{i:03}.json")==pin for i,pin in enumerate(closing["samples"]))
        inside=hi(segment_data["planar"]["largest_segment"]);close=hi(closing["close"])
        terminal_bordered_norm=min(B,close)
        shooting_gains=[close*s+(inside if k<71 else 0) for k,s in enumerate(shift_data["planar"]["terminal_gains"])]
    level_error=max(map(hi,level["row_upper"]))
    cover_progress=[]
    for l,h in zip(sorted(edges),sorted(edges)[1:]):
        known=panel_bounds(family,"planar",l,h)
        errors=[known[k][0] if k in known else F(0) for k in range(72)]
        bound=shooting_seam_bound(errors,B,shooting_gains)+Bl*level_error
        cover_progress.append(dict(interval=list(map(str,(l,h))),panels={k:t[1] for k,t in known.items()},
                                   known_derivative_contribution=str(bound)))
    save(dict(polynomial=poly,levels=digest(grad),green=digest(pre),radius=str(r),cells=cover_progress,
              closing=digest(closing_path) if shooting_gains else None,terminal_gains=shift_data.get("planar",{}).get("gains_file"),
              scope="Contribution from the measured planar panel derivatives and both level rows."),
         root/"family-shooting-derivative-budget.json")
    scale,normal_form_inverse=geometry(chart,load(root/"family-polynomial.json"),anchor)
    forces={};force_files={};witnesses=[]
    for f in (root/"family-forcing").glob("all-*/result.json"):
        d=load(f);l,h=map(F,d["normalized_interval"]);assert d["panels"]==list(range(72)) and d["levels"]
        assert d["ellipse"]==digest(ellipse)
        assert len(d["node_pins"])==d["N"]+1 and d["N"]>=2
        expected=[next(s for (k,p,q),s in signed.items() if k==i and p<=l and h<=q) for i in range(72)]
        assert d["sources"]==expected+[[72,digest(levelfile)]]
        samples=[]
        for i,pin in enumerate(d["node_pins"]):
            path=f.parent/f"{i:03}.json";t=load_pinned(path,pin)
            assert (t["index"],t["N"],t["sources"],t["ellipse"])==(i,d["N"],d["sources"],d["ellipse"])
            if "retained_degrees" in d:
                assert t["retained_degrees"]==d["retained_degrees"] and t["green"]==d["green"]==digest(pre)
            samples.append(hi(t["value"]))
        tail=hi(d["tail"]);leb=hi(d["interpolation_norm"])
        assert tail>=0 and leb>=1 and min(samples)>=0
        midpoint=max(hi(d["model_midpoint_action"]),leb*(max(samples)+tail)+tail)
        seam_errors=list(map(hi,d["individual_seam_remainders"])) if "individual_seam_remainders" in d else [hi(d["seam_remainder"])]*72
        uncertainty=shooting_seam_bound(seam_errors,B,shooting_gains)+Bl*hi(d["level_remainder"])
        value=midpoint+uncertainty
        witness=physical_witness(d,uncertainty,r)
        if witness:
            tape=f.parent/f"{witness['index']:03}.json"
            assert dict(index=witness["index"],**load(tape)["midpoint_witness"])==d["largest_sampled_midpoint_witness"]
            witnesses.append(dict(witness,forcing=digest(f),point=digest(tape),green=digest(pre)))
        edges.update((l,h))
        pin=digest(f);force_files[pin]=f.relative_to(root).as_posix()
        if (l,h) not in forces or value<forces[l,h][0]:forces[l,h]=value,pin
    residual=join_residuals(forces,force_files,r,dict(polynomial=poly,levels_sha=digest(levelfile),ellipse=digest(ellipse),
                   green=digest(pre),closing_green=digest(closing_path) if shooting_gains else None,
                   terminal_gains=shift_data.get("planar",{}).get("gains_file")))
    if targets is not None:
        assert residual and not residual["missing_intervals"] and set(targets)==set(models)
        assert min(targets.values())>=0
        candidate_q=B*targets["planar"]+Bl*level_error
        candidate_slack=(1-candidate_q)*r-F(residual["uniform_full_range_upper"])
        assert candidate_slack>0,"uniform target does not fit the shooting radius"
        print("conditional contraction",float(candidate_q),"slack",float(candidate_slack))
        for mode,eps in targets.items():
            bound=slab_power(mode,scale,normal_form_inverse,segment_data[mode],shift_data[mode],
                             [eps]*72,terminal_bordered_norm,candidate_q)
            print("if every",mode,"panel error is at most",float(eps),"Euclidean power bound",
                  float(F(bound["euclidean_power_upper"])))
    cells=[];existence=[];failures=[];power_inputs={};edges=sorted(edges)
    for l,h in zip(edges,edges[1:]):
        choices=[v for (p,q),v in forces.items() if p<=l and h<=q]
        if not choices:continue
        local={mode:best_panels(family,mode,l,h) for mode in models}
        if len(local["planar"])!=72:continue
        e={mode:max(v for v,_ in pairs) for mode,pairs in local.items() if len(pairs)==72}
        q=shooting_seam_bound([v for v,_ in local["planar"]],B,shooting_gains)+Bl*level_error
        Y,pin=min(choices);slack=(1-q)*r-Y
        evidence=dict(interval=list(map(str,(l,h))),q=str(q),Y=str(Y),slack=str(slack),forcing=pin,
                      maximum_panel_errors={mode:str(v) for mode,v in e.items()},
                      derivative_bounds={mode:[bound_pin for _,bound_pin in local[mode]] for mode in e})
        if slack<=0:
            failures.append(evidence)
            print("failed slab",l,h,"q",float(q),"slack",float(slack));continue
        existence.append(dict(interval=evidence["interval"],q=str(q),Y=str(Y),slack=str(slack),
                              forcing=pin,planar_derivative_bounds=evidence["derivative_bounds"]["planar"]))
        errors={mode:[v for v,_ in local[mode]] for mode in e}
        tests={mode:shift_error_budget(segment_data[mode],shift_data[mode],errors[mode])[2]
               for mode in e if mode in tolerances}
        evidence["shifted_neumann_upper"]={mode:{s:str(t) for s,t in a.items()} for mode,a in tests.items()}
        if any(max(a.values())>=1 for a in tests.values()):
            failures.append(evidence);continue
        if len(e)!=2 or len(tolerances)!=2:continue
        cells.append(evidence);power_inputs[l,h]=(errors,q)
    assert edges[0]==-1 and edges[-1]==1
    base=dict(mass_parameter="shared planet-d/star mass ratio",
             chart=digest(chartpath),reference_masses=chart["masses"],adm_lambda=chart["lambda_reference"],
             radius=str(r),anchor=digest(anchorfile),polynomial=poly,
             nominal_certificate=digest(regional),green=digest(pre),levels=digest(grad),
             closing_green=digest(closing_path) if shooting_gains else None,
             shifted={m:digest(f) for m,f in cyclic.items() if f not in prerequisites},
             terminal_gains={m:d["gains_file"] for m,d in shift_data.items() if "gains_file" in d},panels=72)
    shooting_branch=anchored_component(existence)
    if shooting_branch:
        left=F(shooting_branch[0]["interval"][0]);right=F(shooting_branch[-1]["interval"][1])
        save(dict(base,mass_interval=list(map(str,(center+step*left,center+step*right))),cells=shooting_branch,
                  joins=branch_joins(shooting_branch,r,center,step),
                  shooting_parameters=shooting_parameter_ranges(load(root/"family-polynomial.json"),shooting_branch),
                  conclusion="E36-connected full-orbit relative periodic solutions at fixed invariant levels"),
             root/"family-existence-certificate.json")
        print("full-orbit existence on normalized masses",left,right)
    branch=anchored_component(cells)
    # Positive definiteness is transported along this connected component
    # from the E36 metric. Isolated passing shift inequalities alone do not
    # supply a positive metric on a different component.
    for cell in branch:
        errors,q=power_inputs[tuple(map(F,cell["interval"]))]
        cell["reduced_powers"]={mode:slab_power(mode,scale,normal_form_inverse,segment_data[mode],shift_data[mode],
                                               errors[mode],terminal_bordered_norm,q) for mode in models}
    if cells or failures or witnesses:
        save(dict(base,normalized_edges=list(map(str,edges)),passed_inequalities=cells,failed_inequalities=failures,
                  sampled_radius_violations=witnesses,
                  shifted_error_thresholds={mode:str(v) for mode,v in tolerances.items()}),root/"family-slab-audit.json")
    if len(cells)!=len(edges)-1:print("passed common slabs",len(cells),"/",len(edges)-1)
    if not branch:return
    left=F(branch[0]["interval"][0]);right=F(branch[-1]["interval"][1])
    complete=left==-1 and right==1
    mass=[center+step*left,center+step*right]
    out=dict(base,mass_interval=["0.000013063","0.000013083"] if complete else list(map(str,mass)),
             normalized_edges=[branch[0]["interval"][0]]+[cell["interval"][1] for cell in branch],cells=branch,
             joins=branch_joins(branch,r,center,step),
             shooting_parameters=shooting_parameter_ranges(load(root/"family-polynomial.json"),branch),
             uniform_euclidean_power_upper={mode:str(max(F(c["reduced_powers"][mode]["euclidean_power_upper"]) for c in branch)) for mode in models},
             conclusion="E36-connected relative periodic solutions with uniform reduced planar and normal linear stability")
    dest=root/("full-range-certificate.json" if complete else "family-partial-certificate.json")
    save(out,dest);print("connected existence and reduced stability certificate",dest.name,digest(dest))

if __name__=="__main__":
    if len(sys.argv)==1:run()
    elif len(sys.argv)==4 and sys.argv[1]=="--targets":
        run(dict(planar=F(sys.argv[2]),normal=F(sys.argv[3])))
    else:raise SystemExit("usage: full_certificate.py [--targets PLANAR NORMAL]")
