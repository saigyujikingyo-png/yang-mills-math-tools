"""Full torus loop elimination for the six common-right Wilson paths."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path
import argparse
import gzip
import json

import numpy as np
from scipy.optimize import linprog

from scalar.energy_range_loop_bound import bessel_upper, links, round_up
from scalar.energy_range_wilson_loops import connector, parse_reader
from scalar.ir_shared_path import half_pair, signed_block
from scalar.ward_overlap_attack.adjacent import grouped, independent_edges, independent_subset, link_faces, pair_orbit
from scalar.ward_overlap_attack.attack import ratio_bounds
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, RAW, echelon, glue, merged, normalize, reader, root_rows
from scalar.ward_overlap_attack.indirect_thermal import combination, dual_run, transfer_certificate


HERE = Path(__file__).resolve().parent
BOX = tuple(PERIODS)
RADIUS = bessel_upper(6 * BETA)
ALPHA = F(1,33) + F(1,2_000_000)
INPUTS = ("indirect_certificate.json.gz", "indirect_thermal_certificate.json.gz", "path_gram_certificate.json.gz")


def pairs(row):
    return [[k, str(v)] for k, v in sorted(row.items()) if v]


def unpack(row):
    return {k: F(v) for k, v in row}


def read_gzip(name):
    with gzip.open(HERE / name, "rt") as handle:
        return json.load(handle)


def adjacent_geometry(channel):
    _, periods, left, right = parse_reader(reader(channel))
    w1 = defaultdict(F)
    trace, caps, representatives = {}, {}, {}
    orbit_weights = defaultdict(F)
    for d in product(range(4), repeat=3):
        for ob, a, wa in left:
            for pb, b, wb in right:
                end = tuple(v + y for v, y in zip(pb, (*d, 0)))
                route = connector(ob, end, 1, periods)
                double = glue(a, b, route)
                for w in double:
                    w1[w] += wa * wb / 2
                pa = tuple(sorted({abs(v)-1 for v in a}))
                qb = tuple(sorted({abs(v)-1 for v in b}))
                # Both source plaquettes run along positive native coordinate edges first.
                assert a[:2] == tuple(abs(v) for v in a[:2]) and b[:2] == tuple(abs(v) for v in b[:2])
                shifts = (*d, 1+pb[3]-ob[3])
                disp = [(2*y + int(j in qb)-int(j in pa)) % (2*n) for j, (y, n) in enumerate(zip(shifts, BOX))]
                key = pair_orbit(pa, qb, tuple(min(y, 2*n-y) for y, n in zip(disp, BOX)))
                orbit_weights[key] += wa * wb
                previous = representatives.setdefault(key, double)
                eq = merged([(w, 1) for w in double] + [(w, -1) for w in previous])
                if eq:
                    trace.setdefault(eq, {"kind": "adjacent_plaquette_pair_orbit", "orbit": key,
                                          "double_trace_words_first": double, "double_trace_words_second": previous})
    native = grouped(channel, BOX, 1)
    assert {key:v for key,v in orbit_weights.items() if v} == native
    for key, double in representatives.items():
        chosen = independent_edges(key, BOX, 1)
        caps[key] = (double, len(chosen))
    return {w:v for w,v in w1.items() if v}, trace, caps, native


def selected_steps(word):
    edges = links(word, PERIODS)
    counts = Counter(edges)
    steps = [i for i, edge in enumerate(edges) if counts[edge] == 1]
    faces = [link_faces(edges[i], BOX) for i in steps]
    graph = tuple(sum(1 << j for j, right in enumerate(faces) if i != j and not left.isdisjoint(right))
                  for i, left in enumerate(faces))
    mask = independent_subset(graph)
    return [i for j, i in enumerate(steps) if mask & (1 << j)]


@cache
def tight_adjacent_certificate():
    numerator = defaultdict(F)
    for k,c in RAW.items():
        numerator[int(k)-1] += c
        numerator[11-int(k)] += c
    upper,cell,index,*_ = ratio_bounds(tuple(numerator.items()),((0,F(1)),(10,F(1))),11)
    assert upper < ALPHA
    return {"alpha":str(ALPHA),"depth":11,"cell":cell,"index":index,"largest_Bernstein_ratio":str(upper)}


def rank_one_row(matrix, vector):
    norm = sum(x*x for x in vector)
    row = defaultdict(int)
    for i,vi in enumerate(vector):
        for j,vj in enumerate(vector):
            row[matrix[i][j]] += vi*vj
    return {k:F(v,norm) for k,v in row.items() if v}


def full_path_gram(common, word_ids):
    legs = [tuple(t["left_path"]) for t in common["six_target_legs"]]+[tuple(common["common_right_path"])]
    matrix = [[word_ids[half_pair(a,b,common["axis"])] for b in legs] for a in legs]
    assert matrix==list(map(list,zip(*matrix)))
    keys = sorted(set(sum(matrix,[])))
    assert len(keys)==22
    translate = {w:j for j,w in enumerate(keys)}
    mask = np.array([[translate[w] for w in row] for row in matrix])
    coeff = np.array([float(F(t["coefficient"])) for t in common["six_target_legs"]])
    objectives = [np.bincount(mask[:-1,:-1].ravel(), np.outer(coeff,coeff).ravel(), minlength=len(keys)),
                  np.bincount(mask[:-1,-1],coeff,minlength=len(keys))]
    rays, floats = {}, []
    for functional in objectives:
        for _ in range(450):
            result = linprog(-functional,A_ub=-np.asarray(floats) if floats else None,
                             b_ub=[0]*len(floats) if floats else None,bounds=[(-1,1)]*len(keys),method="highs")
            assert result.success
            evals, vectors = np.linalg.eigh(result.x[mask])
            if evals[0]>-2e-6:
                break
            additions = 0
            for e,v in zip(evals,vectors.T):
                if e>=-2e-6:
                    continue
                ints = tuple(int(x) for x in np.rint(v*262144))
                for oriented in (ints, (*ints[:-1],-ints[-1])):
                    if next(k for k in oriented if k)<0:
                        oriented=tuple(-k for k in oriented)
                    if oriented in rays:
                        continue
                    row = rank_one_row(matrix,oriented)
                    rays[oriented] = row
                    floats.append([float(row.get(w,0)) for w in keys])
                    additions += 1
            if not additions:
                break
    return matrix,list(rays),[(f"seven_paths_{j}",row,F(0)) for j,row in enumerate(rays.values())]


def old_cuts(channel, thermal, gram, target):
    w = {k:unpack(row) for k,row in thermal["W_rows"]}
    mirrors = [(f"mirror{k}", combination([(1,w[k]),(-1,w[12-k])])) for k in range(2,6)]
    cuts = [(f"W{k}",row,F(0)) for k,row in w.items()]
    cuts += [(f"d2{k}",combination([(1,w[k]),(-2,w[k+1]),(1,w[k+2])]),F(0)) for k in range(2,9)]
    cuts += [("heat",{i:-v for i,v in w[2].items()},-transfer_certificate(channel)),
             ("midcircle",combination([(F(1,4),w[2]),(-F(1,4),w[6]),(-1,target)]),F(0))]
    cuts += [(label,unpack(row),F(h)) for label,row,h in gram["cuts_after_original_18"]]
    return w, [(l,row) for l,row in mirrors if row], cuts


def run(base, thermal, gram, adjacent):
    channel = thermal["channel"]
    target = unpack(base["target"])
    old_words = base["word_table"] + thermal["additional_word_table"]
    common = signed_block(base, thermal, gram, F(1,4))
    selected = {v["id"]:F(v["coefficient"]) for v in common["six_target_legs"]}
    right = {common["right_diagonal_id"]:F(1)}
    norm_words = {tuple(v["word"]):F(v["coefficient"]) for v in common["norm_row"]}
    seeds = set(norm_words) | {tuple(old_words[i]) for i in (selected | right)}
    sd = {}
    for seed in sorted(seeds):
        for row, root in root_rows(seed).items():
            sd.setdefault(row, {"kind":"single_native_link_SD","root":root,"seed":seed})
    w1_words, orbits, caps, weights = adjacent_geometry(channel)
    assert () in w1_words
    geometry = dict(orbits) | sd
    needed = set(w1_words) | seeds | {w for row in geometry for w,c in row}
    for double, _ in caps.values():
        needed.update(double)
    word_ids = {}
    for i, word in enumerate(old_words):
        key = tuple(word)
        if key in needed:
            word_ids[key] = i
    new_words = sorted(needed-word_ids.keys())
    word_ids.update({w:len(old_words)+j for j,w in enumerate(new_words)})
    def word_of(i):
        return tuple(old_words[i]) if i < len(old_words) else new_words[i-len(old_words)]
    def as_ids(row):
        return {word_ids[w]:c for w,c in row.items()}
    raw = [dict(v["entries"]) for v in base["raw_rows"]]
    old_raw_count = len(raw)
    previous = {tuple(sorted(row.items())) for row in raw}
    extra_raw = []
    all_sd_ids = set()
    for row, source in sorted(geometry.items()):
        eq = normalize({word_ids[w]:c for w,c in row})
        if source["kind"] == "single_native_link_SD":
            all_sd_ids.update(i for i,c in eq)
        if eq in previous:
            continue
        previous.add(eq)
        raw.append(dict(eq))
        extra_raw.append(source | {"entries":list(eq)})
    norm, w1 = as_ids(norm_words), as_ids(w1_words)
    readouts = {"L":target, "R":combination([(1,target),(-1,selected)]), "S":selected, "D":right, "N":norm, "W1":w1}
    w, mirrors, cuts = old_cuts(channel, thermal, gram, target)
    original_cut_count = len(cuts)
    norm_cap = F(common["norm_upper"])
    w1_cap = F(adjacent["W1_upper_exact"])
    transfer = F(adjacent["signed_rows"][0]["moment_proof"]["upper_per_W1_exact"])
    cuts += [("identity", {word_ids[()]:F(1)}, F(1)),
             ("W1",w1,F(0)),
             ("W1-W2",combination([(1,w1),(-1,w[2])]),F(0)),
             ("d2_1",combination([(1,w1),(-2,w[2]),(1,w[3])]),F(0)),
             ("W1_native_cap",combination([(-1,w1)]),-w1_cap),
             ("adjacent_Bernstein",combination([(transfer,w1),(-1,target)]),F(0)),
             ("common_D_positive",right,F(0)), ("common_N_positive",norm,F(0)),
             ("common_N_cap",combination([(-1,norm)]),-norm_cap)]
    orbit_caps = []
    check_w1 = F()
    for j, (key,(double,native_edges)) in enumerate(sorted(caps.items())):
        pair = combination([(F(1,2),{word_ids[ww]:F(1)}) for ww in double])
        value = RADIUS**native_edges
        check_w1 += abs(weights.get(key,0))*value
        for sign in (-1,1):
            cuts.append((f"adjacent_orbit_{j}_{sign:+d}",combination([(sign,pair)]),-value))
        orbit_caps.append({"key":key,"word_ids":[word_ids[i] for i in double],"edge_count":native_edges})
    assert check_w1 == w1_cap
    rulers = {F(common["adaptive_ruler"])}
    rulers.update(sign*F(2)**j for j in range(-7,8) for sign in (-1,1))
    rulers.update(sign*v for v in (F(1,10),F(1,3),F(2,3),F(5,6),F(3,2),F(3),F(6))
                  for sign in (-1,1))
    for r in sorted(rulers):
        cuts.append((f"common_Gram_{r}",combination([(1,right),(r*r,norm),(-2*r,selected)]),F(0)))
    tight = tight_adjacent_certificate()
    cuts.append(("adjacent_tight",combination([(ALPHA,w1),(-1,target)]),F(0)))
    matrix,rays,gram_cuts=full_path_gram(common,word_ids)
    cuts.extend(gram_cuts)
    active = set(thermal["extra_8_ring_patch"]) | all_sd_ids
    for _,row,_ in cuts:
        active.update(row)
    direct = {j for j,row in enumerate(raw) if row.keys()<=active}
    print(channel,"input",len(raw),"active",len(active),"new rows",len(extra_raw),flush=True)
    _, _, projected, _ = echelon(raw, active, direct)
    print(channel,"projected",len(projected),flush=True)
    steps = {i:selected_steps(word_of(i)) for i in sorted(active)}
    radii = {i:RADIUS**len(v) for i,v in steps.items()}
    original_radii = {i:RADIUS**min(2,len(v)) for i,v in steps.items()}
    obj = {name:{name:F(1)} for name in ("L","R","S","D","N","W1")}
    obj.update({"minus_"+name:{name:F(-1)} for name in ("R","S")})
    for lam in (F(-8),F(-4),F(-1),F(1,4),F(1,2),F(1),F(2),F(4),F(8)):
        obj[f"R+{lam}D"] = {"R":F(1),"D":lam}
    for lam in (F(1,2),F(1),F(2),F(4)):
        obj[f"R+{lam}D+N/{4*lam}"] = {"R":F(1),"D":lam,"N":1/(4*lam)}
    duals = {}
    for name, components in obj.items():
        functional = combination([(c,readouts[k]) for k,c in components.items()])
        duals[name] = dual_run(functional,radii,raw,projected,mirrors,cuts,2**29)
        print(channel,name,duals[name]["upper_round_up"],flush=True)
    anchor = dual_run(target,original_radii,raw,projected,mirrors,cuts,2**29)
    stored = thermal["positive_two_level_witness"]
    norm_value = F(stored["thermal_pair_weight_exact"])/4
    candidate = {i:norm_value*F(v) for i,v in stored["word_values_before_single_scale"]}
    candidate[word_ids[()]] = F(1)
    def value(row):
        return sum(c*candidate.get(i,0) for i,c in row.items())
    old_values = {k:value(row) for k,row in readouts.items()}
    assert old_values["L"] == old_values["S"] == F(common["selected_value"]) > 0
    assert old_values["R"] == old_values["D"] == 0
    assert all(not value(row) for row in raw[:old_raw_count])
    adaptive = F(common["adaptive_ruler"])
    assert old_values["D"]+adaptive**2*norm_cap-2*adaptive*old_values["S"] == F(common["strict_cut_upper"]) < 0
    summary = {"channel":channel,"periods":PERIODS,"beta":str(BETA),"old_raw_rows":old_raw_count,
               "new_raw_SD_rows":sum(v["kind"]=="single_native_link_SD" for v in extra_raw),
               "new_adjacent_orbit_equalities":sum(v["kind"]=="adjacent_plaquette_pair_orbit" for v in extra_raw),
               "rooted_seed_count":len(seeds),"distinct_generated_seed_SD_rows":len(sd),
               "native_norm_words":len(norm),"norm_words_outside_previous_dictionary":sum(i>=len(old_words) for i in norm),
               "adjacent_plaquette_orbits":len(orbit_caps),"W1_nonzero_words_including_identity":len(w1),
               "active_words":len(active),"total_available_words":len(old_words)+len(new_words),
               "direct_raw_rows":len(direct),"projected_rank":len(projected),
               "projected_indirect_rank":sum(not direct for _,_,direct in projected),"old_cuts":original_cut_count,
               "all_cuts":len(cuts),"common_gram_rulers":len(rulers),
               "seven_path_integer_rays":len(rays),
               "maximum_selected_single_link_counts":dict(sorted(Counter(map(len,steps.values())).items())),
               "previous_independent_adjacent_L_upper":adjacent["signed_rows"][0]["upper_round_up"],
               "joint_L_upper_with_original_two_link_radii":anchor["upper_round_up"],
               "old_norm_cap":round_up(norm_cap),"refined_wordbox_norm_upper":round_up(sum(abs(c)*radii[i] for i,c in norm.items())),
               "old_witness_S":float(old_values["S"]),"old_witness_D":str(old_values["D"]),
               "old_witness_R":str(old_values["R"]),"old_witness_cut_upper":float(F(common["strict_cut_upper"])),
               "old_zero_extension_additional_SD_violations":sum(bool(value(dict(v["entries"]))) for v in extra_raw if v["kind"]=="single_native_link_SD"),
               "old_zero_extension_adjacent_orbit_violations":sum(bool(value(dict(v["entries"]))) for v in extra_raw if v["kind"]=="adjacent_plaquette_pair_orbit"),
               "joint_support_rounded_up":{k:v["upper_round_up"] for k,v in duals.items()}}
    return {"summary":summary, "new_word_table_after_base_and_thermal":new_words, "additional_original_rows":extra_raw,
            "root_seeds":[word_ids[w] for w in sorted(seeds)],"source_common_right_block":common,"physical_adjacent_orbit_caps":orbit_caps,
            "tight_adjacent_transfer_certificate":tight,"seven_path_matrix":matrix,"seven_path_integer_rays":rays,
            "readouts":{k:pairs(row) for k,row in readouts.items()},"selected_native_edge_step_indices":list(steps.items()),
            "all_positive_rows":[[k,pairs(row),str(h)] for k,row,h in cuts],"mirrors":[[k,pairs(row)] for k,row in mirrors],
            "projected":[{"row":pairs(row),"from_raw":pairs(pr),"direct":di} for row,pr,di in projected],
            "objectives":{name:{k:str(v) for k,v in obj[name].items()} for name in obj},"support_duals":duals,
            "L_two_link_radii_dual":anchor,"old_zero_extension_readouts":{k:str(v) for k,v in old_values.items()}}


def verify(base, thermal, result):
    words = base["word_table"]+thermal["additional_word_table"]+result["new_word_table_after_base_and_thermal"]
    raw = [dict(q["entries"]) for q in base["raw_rows"]+result["additional_original_rows"]]
    channel = result["summary"]["channel"]
    w1, orbit_eq, caps, _ = adjacent_geometry(channel)
    id_by_word = {tuple(words[i]):i for i,_ in result["selected_native_edge_step_indices"]}
    assert {id_by_word[w]:c for w,c in w1.items()} == unpack(result["readouts"]["W1"])
    for row in result["additional_original_rows"]:
        keyed = [(tuple(words[i]),v) for i,v in row["entries"]]
        canonical = merged(keyed)
        if row["kind"] == "single_native_link_SD":
            assert canonical in root_rows(tuple(row["seed"])) and tuple(row["root"]) == root_rows(tuple(row["seed"]))[canonical]
        else:
            assert canonical in orbit_eq
    assert len(caps)==len(result["physical_adjacent_orbit_caps"])
    for item in result["projected"]:
        assert combination([(v,raw[i]) for i,v in unpack(item["from_raw"]).items()]) == unpack(item["row"])
    radii = {}
    for i, step_indices in result["selected_native_edge_step_indices"]:
        edges = links(tuple(words[i]),PERIODS)
        counts = Counter(edges)
        seen = set()
        for step in step_indices:
            assert counts[edges[step]]==1
            touched = link_faces(edges[step], BOX)
            assert seen.isdisjoint(touched)
            seen.update(touched)
        radii[i] = RADIUS**len(step_indices)
    old_radii = {i:RADIUS**min(2,len(v)) for i,v in result["selected_native_edge_step_indices"]}
    cuts = {k:(unpack(row),F(h)) for k,row,h in result["all_positive_rows"]}
    assert result["tight_adjacent_transfer_certificate"]==tight_adjacent_certificate()
    block = result["source_common_right_block"]
    legs = [tuple(t["left_path"]) for t in block["six_target_legs"]]+[tuple(block["common_right_path"])]
    matrix = [[id_by_word[half_pair(a,b,block["axis"])] for b in legs] for a in legs]
    assert matrix==result["seven_path_matrix"]
    for j,vector in enumerate(result["seven_path_integer_rays"]):
        assert cuts[f"seven_paths_{j}"]==(rank_one_row(matrix,vector),0)
    mirrors = {k:unpack(row) for k,row in result["mirrors"]}
    readouts = {k:unpack(row) for k,row in result["readouts"].items()}
    obj = result["objectives"] | {"L_two_link_radii":{"L":"1"}}
    duals = result["support_duals"] | {"L_two_link_radii":result["L_two_link_radii_dual"]}
    for name, dual in duals.items():
        functional = combination([(F(v),readouts[k]) for k,v in obj[name].items()])
        positive = {k:F(v) for k,v in dual["positive_cut_multipliers"].items()}
        assert all(v>=0 for v in positive.values())
        rows = [(1,functional)] + [(v,raw[i]) for i,v in unpack(dual["raw_loop_equality_multipliers"]).items()]
        rows += [(F(v),mirrors[k]) for k,v in dual["mirror_equality_multipliers"].items()]
        rows += [(v,cuts[k][0]) for k,v in positive.items()]
        residual = combination(rows)
        limits = old_radii if name=="L_two_link_radii" else radii
        budget = sum(abs(v)*limits[i] for i,v in residual.items())-sum(v*cuts[k][1] for k,v in positive.items())
        assert budget==F(dual["upper_exact"]) and round_up(budget)==dual["upper_round_up"]
    print("verified",channel,len(raw),len(result["projected"]),len(duals),"rational objectives",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    data = [read_gzip(name) for name in INPUTS]
    output_name = "shared_dictionary_certificate.json.gz"
    if args.verify:
        for a,b,result in zip(data[0],data[1],read_gzip(output_name),strict=True):
            verify(a,b,result)
        return
    adjacent = json.loads((HERE/"adjacent.json").read_text())[:2]
    results = []
    for a,b,c,adj in zip(*data,adjacent,strict=True):
        result = run(a,b,c,adj)
        verify(a,b,result)
        results.append(result)
    (HERE/output_name).write_bytes(gzip.compress(json.dumps(results,separators=(",",":")).encode(),mtime=0))
    (HERE/"shared_dictionary.json").write_text(json.dumps([r["summary"] for r in results],indent=2)+"\n")


if __name__ == "__main__":
    main()
