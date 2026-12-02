"""Merge the two full Wilson dictionaries by literal native torus word."""

from collections import Counter
from fractions import Fraction as F
import argparse
import gzip
import hashlib
import json

from scalar.energy_range_loop_bound import round_up
from scalar.shared_adjacent_heatbath import signed_amplitude, verify_cubic_decomposition
from scalar.ward_overlap_attack.adjacent import grouped
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, echelon, normalize
from scalar.ward_overlap_attack.indirect_thermal import combination, dual_run
from scalar.ward_overlap_attack.shared_dictionary import ALPHA, HERE, RADIUS, pairs, read_gzip, unpack


INPUT = ("indirect_certificate.json.gz","indirect_thermal_certificate.json.gz","shared_dictionary_certificate.json.gz")
OUTPUT = "shared_joint_certificate.json.gz"


def remap(row, ids):
    return {ids[i]:v for i,v in row.items()}


def load_native():
    base, thermal, shared = [read_gzip(name) for name in INPUT]
    sources = dict(zip(("M","E"),zip(base,thermal,shared,strict=True),strict=True))
    lookup, maps, origins = {}, {}, []
    raw, raw_origin, known, source_counts = [], [], {}, {}
    for channel in ("E","M"):
        b,t,s = sources[channel]
        ids = []
        words = b["word_table"]+t["additional_word_table"]+s["new_word_table_after_base_and_thermal"]
        for source_id,w in enumerate(words):
            key = bytes(x+4 for x in w)
            i = lookup.setdefault(key,len(lookup))
            ids.append(i)
            if i==len(origins):
                origins.append((channel,source_id))
        assert len(set(ids))==len(ids)
        maps[channel]=ids
        rows = b["raw_rows"]+s["additional_original_rows"]
        before = len(raw)
        for j,row in enumerate(rows):
            eq = normalize({ids[k]:v for k,v in row["entries"]})
            if eq not in known:
                known[eq]=len(raw)
                raw.append(dict(eq))
                raw_origin.append((channel,j))
        source_counts[channel] = {"local_words":len(ids),"local_raw_rows":len(rows),"new_distinct_raw_rows":len(raw)-before}
    print("unified native words",len(lookup),"rows",len(raw),flush=True)
    return sources,maps,origins,raw,raw_origin,source_counts


def conditions(sources, maps):
    verify_cubic_decomposition()
    cuts,mirrors,outputs,radii,times = [],[],{}, {},{}
    for channel,(base,thermal,s) in sources.items():
        ids = maps[channel]
        for i,steps in s["selected_native_edge_step_indices"]:
            rad=RADIUS**len(steps)
            assert radii.get(ids[i],rad)==rad
            radii[ids[i]]=rad
        for k,row,h in s["all_positive_rows"]:
            cuts.append((channel+"/"+k,remap(unpack(row),ids),F(h)))
        for k,row in s["mirrors"]:
            mirrors.append((channel+"/"+k,remap(unpack(row),ids)))
        for name,row in s["readouts"].items():
            outputs[channel+name]=remap(unpack(row),ids)
        times[channel]={k:remap(unpack(row),ids) for k,row in thermal["W_rows"]}
        times[channel][1]=outputs[channel+"W1"]
    assert outputs["MD"]==outputs["ED"] and len(outputs["MD"])==1
    norm_union=set(outputs["MN"])|set(outputs["EN"])
    assert (len(outputs["MN"]),len(outputs["EN"]),len(norm_union)) == (15,15,20)
    w = {k:combination([(1,times["M"][k]),(-1,times["E"][k])]) for k in range(1,11)}
    add = []
    add += [(f"scalar_W{k}",row,F()) for k,row in w.items()]
    add += [(f"scalar_d2_{k}",combination([(1,w[k]),(-2,w[k+1]),(1,w[k+2])]),F()) for k in range(1,9)]
    add += [("scalar_W1-W2",combination([(1,w[1]),(-1,w[2])]),F()),
            ("scalar_tight_adjacent",combination([(ALPHA,w[1]),(-1,outputs["ML"]),(1,outputs["EL"])]),F()),
            ("scalar_midcircle",combination([(F(1,4),w[2]),(-F(1,4),w[6]),(-1,outputs["ML"]),(1,outputs["EL"])]),F())]
    costs = {q["channel"]:F(q["W1_upper_exact"]) for q in json.loads((HERE/"signed_adjacent_bounds.json").read_text())
             if q["periods"]==PERIODS}
    signs={"mixed":(1,0),"shear":(0,1),"mixed-shear":(1,-1),"mixed+shear":(1,1),
           "shear+scalar/4":(F(1,4),F(3,4))}
    native=combination([(F(1,4),grouped("mixed",tuple(PERIODS),1)),
                        (F(3,4),grouped("shear",tuple(PERIODS),1))])
    quarter,quarter_proof=signed_amplitude(native,BETA)
    assert F(quarter_proof["distinct_l1"])==F(1023,4) and F(quarter_proof["coincident_positive"])==F(1,4)
    assert costs.setdefault("shear+scalar/4",quarter)==quarter
    assert set(costs)==set(signs)
    for key,(m,e) in signs.items():
        current=combination([(m,outputs["MW1"]),(e,outputs["EW1"])])
        add.append(("signed_adjacent_cap_"+key,combination([(-1,current)]),-costs[key]))
    cuts += [("joint/"+k,row,h) for k,row,h in add]
    return cuts,mirrors,outputs,radii,add,norm_union


def objectives():
    return {"L_M":{"ML":1},"L_E":{"EL":1},"L_M+L_E":{"ML":1,"EL":1},
            "R_M":{"MR":1},"R_E":{"ER":1},"D":{"MD":1},"N_M":{"MN":1},"N_E":{"EN":1},
            "N_M+N_E":{"MN":1,"EN":1},"S_M+S_E":{"MS":1,"ES":1},"-S_M-S_E":{"MS":-1,"ES":-1},
            "R_M+R_E":{"MR":1,"ER":1},"R_M+R_E+D":{"MR":1,"ER":1,"MD":1},
            "R_M+R_E-4D":{"MR":1,"ER":1,"MD":-4},"R_E+D":{"ER":1,"MD":1}}


def check_duals(duals, spec, outputs, radii, raw, mirrors, cuts):
    eq = dict(mirrors)
    inequalities = {k:(r,h) for k,r,h in cuts}
    for name,dual in duals.items():
        t = combination([(F(c),outputs[k]) for k,c in spec[name].items()])
        raw_y = unpack(dual["raw_loop_equality_multipliers"])
        eq_y = {k:F(c) for k,c in dual["mirror_equality_multipliers"].items()}
        y = {k:F(c) for k,c in dual["positive_cut_multipliers"].items()}
        assert all(v>=0 for v in y.values())
        residual = combination([(1,t),*((v,raw[k]) for k,v in raw_y.items()),*((v,eq[k]) for k,v in eq_y.items()),
                                *((v,inequalities[k][0]) for k,v in y.items())])
        cap = sum(abs(c)*radii[k] for k,c in residual.items()) - sum(v*inequalities[k][1] for k,v in y.items())
        assert str(cap)==dual["upper_exact"] and round_up(cap)==dual["upper_round_up"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    sources,maps,origins,raw,raw_origin,counts=load_native()
    cuts,mirrors,outputs,radii,add,norm_union=conditions(sources,maps)
    spec=objectives()
    if args.verify:
        result=read_gzip(OUTPUT)
        assert result["objectives"]==spec and result["raw_row_provenance"]==[list(q) for q in raw_origin]
        assert result["new_coupled_rows"]==[[k,pairs(row),str(h)] for k,row,h in add]
        for q in result["joint_projection"]:
            assert combination([(v,raw[i]) for i,v in unpack(q["from_raw"]).items()])==unpack(q["row"])
        check_duals({"L_E":result["E_before_quarter_scalar_cap"]},spec,outputs,radii,raw,mirrors,cuts)
        check_duals(result["support_duals"],spec,outputs,radii,raw,mirrors,cuts)
        print("verified all joint projections and support duals",len(result["joint_projection"]),len(spec),flush=True)
        return
    active=set(radii)
    direct={k for k,row in enumerate(raw) if row.keys()<=active}
    _,_,pr,_=echelon(raw,active,direct)
    print("joint rank",len(pr),"active",len(active),"cut count",len(cuts),flush=True)
    duals={}
    for name,components in spec.items():
        t=combination([(F(c),outputs[k]) for k,c in components.items()])
        duals[name]=dual_run(t,radii,raw,pr,mirrors,cuts,2**29)
        if name in ("N_M+N_E","S_M+S_E","-S_M-S_E"):
            local=[cut for cut in cuts if "/seven_paths_" in cut[0]]
            used={k for _,row,_ in local for k in row}
            face_dual=dual_run(t,{k:radii[k] for k in used},[],[],[],local,2**29)
            if F(face_dual["upper_exact"])<F(duals[name]["upper_exact"]):
                duals[name]=face_dual
        if name=="N_M+N_E":
            earlier=[cut for cut in cuts if cut[0]!="joint/signed_adjacent_cap_shear+scalar/4"]
            earlier_dual=dual_run(t,radii,raw,pr,mirrors,earlier,2**29)
            if F(earlier_dual["upper_exact"])<F(duals[name]["upper_exact"]):
                duals[name]=earlier_dual
        print(name,duals[name]["upper_round_up"],flush=True)
    before_quarter=[cut for cut in cuts if cut[0]!="joint/signed_adjacent_cap_shear+scalar/4"]
    prior=dual_run(outputs["EL"],radii,raw,pr,mirrors,before_quarter,2**29)
    check_duals({"L_E":prior},spec,outputs,radii,raw,mirrors,cuts)
    check_duals(duals,spec,outputs,radii,raw,mirrors,cuts)
    origin_digest=hashlib.sha256(json.dumps(origins,separators=(",",":")).encode()).hexdigest()
    s={"periods":PERIODS,"beta":str(BETA),"native_id_order":"all E words, then missing M words in their original order",
       "native_word_counts":counts,"all_native_words":len(origins),"shared_physical_words_across_sources":sum(len(v) for v in maps.values())-len(origins),
       "word_id_provenance_sha256":origin_digest,"all_distinct_raw_equations":len(raw),
       "raw_equations_shared_by_channels":sum(q["local_raw_rows"] for q in counts.values())-len(raw),
       "active_words":len(active),"direct_raw_rows":len(direct),"projected_rank":len(pr),
       "indirect_projection_rank":sum(not di for _,_,di in pr),"separate_channel_projection_ranks":
            {ch:q[2]["summary"]["projected_rank"] for ch,q in sources.items()},
       "mirrors":len(mirrors),"all_positive_rows":len(cuts),"additional_coupled_or_signed_rows":len(add),
       "separate_norm_words":[len(outputs["MN"]),len(outputs["EN"])],"norm_union_size":len(norm_union),
       "shared_D_native_id":next(iter(outputs["MD"])),"support_rounded_up":{k:q["upper_round_up"] for k,q in duals.items()},
       "explicit_coupled_multipliers":{k:[name for name in q["positive_cut_multipliers"] if name.startswith("joint/")]
                                      for k,q in duals.items()}}
    result={"summary":s,"raw_row_provenance":raw_origin,"joint_norm_physical_ids":sorted(norm_union),
            "readouts":{k:pairs(row) for k,row in outputs.items()},"objectives":spec,
            "new_coupled_rows":[[k,pairs(row),str(h)] for k,row,h in add],
            "joint_projection":[{"row":pairs(row),"from_raw":pairs(proof),"direct":di} for row,proof,di in pr],
            "support_duals":duals,"E_before_quarter_scalar_cap":prior}
    (HERE/OUTPUT).write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
    (HERE/"shared_joint.json").write_text(json.dumps(s,indent=2)+"\n")
    print("wrote",OUTPUT,flush=True)


if __name__=="__main__":
    main()
