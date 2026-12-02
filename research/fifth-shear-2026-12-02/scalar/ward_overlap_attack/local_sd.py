"""Explicit glued SU(2) loop rows for a one-site copy of the archive source.

The separate fully spatially projected certificate is computed by attack.py.
Run with python3 -B -m scalar.ward_overlap_attack.local_sd.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import gzip
import json

from scalar.energy_range_loop_bound import (bessel_upper, certify, check_haar_derivative,
        heatbath_edges, incident, links, round_up, sd_row)
from scalar.energy_range_wilson_loops import loop_products, parse_reader
from scalar.rest_variance_endpoints import expand_raw
from scalar.ward_overlap_attack.attack import budget_cap, rational_map, signed_row


HERE = Path(__file__).resolve().parent


def canonical_reader(length,side):
    raw = []
    def face(a,b):
        return [direction for direction in (a,b,-a,-b) for _ in range(side)]
    for j in (2,3):
        raw.append({"offset":[0,0,0,0],"weight":"-1","path":face(j,4)})
        for when in (0,side):
            raw.append({"offset":[0,0,0,when],"weight":"1/2","path":face(1,j)})
    # The operator in (t,t+ell) is reflected into itself about its middle
    # time plane. Both raw source placements here have the same block origin.
    return {"periods":[length]*4,"step_links":side,"left":raw,"right":raw}


def projected_pair_geometry(length,side):
    reader = canonical_reader(length,side)
    periods = reader["periods"]
    need = 1 if side==1 else 4
    def groups(term,time):
        shifted = []
        for point,axis in links(term["path"],periods):
            base = tuple((x+y+(time if d==3 else 0))%length
                         for d,(x,y) in enumerate(zip(point,term["offset"])))
            if axis!=3:
                shifted.append((base,axis))
        candidates = [[e] for e in shifted] if side==1 else [
            [e for e in shifted if e[1]==axis] for axis in range(3)]
        eligible = []
        for group in candidates:
            if len(group)!=need:
                continue
            union = set()
            for edge in group:
                union.update(incident(edge,periods))
            if len(union)==6*need:
                eligible.append(group)
        return eligible
    def disjoint_under_every_spatial_shift(a,b):
        gap = abs(a[0][3]-b[0][3])
        gap = min(gap,length-gap)
        return gap>=2 or (gap==1 and a[1]!=b[1])
    certificates = []
    for i,a in enumerate(reader["left"]):
        for j,b in enumerate(reader["right"]):
            safe = next((l,r) for l in groups(a,0) for r in groups(b,2*side)
                        if all(disjoint_under_every_spatial_shift(e,f) for e in l for f in r))
            certificates.append({"left_term":i,"right_term":j,
                 "left_positive_edges":[[*p,ax+1] for p,ax in safe[0]],
                 "right_positive_edges_before_spatial_translation":[[*p,ax+1] for p,ax in safe[1]]})
    assert len(certificates)==36
    return {"native_length":length,"native_side":side,"lag_native_links":2*side,
            "root_incident_face_sets_disjoint_for_every_spatial_displacement":True,
            "reader":reader,"selection_pairs":certificates}


def objective_for(reader,raw_row):
    stride,periods,left,right = parse_reader(reader)
    coefs = defaultdict(F)
    for k,val in raw_row.items():
        for word,factor in loop_products(left,right,int(k)*stride,periods).items():
            coefs[word] += val*factor
    return {"periods":periods,"step_links":stride,"objective_by_loop":[
        {"path":list(w),"coefficient":str(v)} for w,v in sorted(coefs.items()) if v]}


def primal_certificate(objective,report):
    periods = objective["periods"]
    beta = F(report["beta"])
    rad = bessel_upper(6*beta)
    target = {tuple(x["path"]):F(x["coefficient"]) for x in objective["objective_by_loop"]}
    rows = [sd_row(tuple(y["rooted_path"]),beta,periods) for y in report["multipliers"]]
    residual = dict(target)
    for y,row in zip(report["multipliers"],rows):
        for word,co in row.items():
            residual[word] = residual.get(word,F())-F(y["y"])*co
    given = {tuple(term["path"]):F(term["coefficient"]) for term in report["residual"]}
    assert {word:v for word,v in residual.items() if v} == given
    assert () not in target and all(() not in row for row in rows)
    incidence = Counter(w for row in rows for w in row)
    radii = {w:rad**len(heatbath_edges(w,periods)) for w in set(target)|set(incidence)}
    signed = {w:(1 if c>0 else -1)*radii[w] for w,c in target.items()}
    private,scale = [],F(1)
    for row in rows:
        need = -sum(c*signed.get(w,F()) for w,c in row.items())
        free = [w for w in row if w not in target and incidence[w]==1]
        capacity = sum((abs(row[w])*radii[w] for w in free),F())
        if need:
            scale = min(scale,capacity/abs(need))
        private.append((free,need,capacity))
    assert scale>0
    values = {w:scale*v for w,v in signed.items()}
    for row,(free,need,capacity) in zip(rows,private):
        if capacity and need:
            for w in free:
                values[w] = scale*need*radii[w]*(1 if row[w]>0 else -1)/capacity
    assert all(sum(c*values.get(w,0) for w,c in row.items())==0 for row in rows)
    assert all(abs(v)<=radii[w] for w,v in values.items())
    positive = sum(c*values[w] for w,c in target.items())
    heat0 = sum(abs(c)*radii[w] for w,c in target.items())
    heat1 = sum(abs(c)*radii[w] for w,c in given.items())
    best = min(heat0,heat1,F(report["box_zero_multiplier"]),F(report["box_row_multiplier"]))
    assert round_up(best)==report["best_of_these_upper"] and 0<positive<=best
    return {"thermal_radius_feasible_fraction":str(scale),"feasible_target_value_exact":str(positive),
            "feasible_target_value":float(positive),"best_upper_exact":str(best),
            "nonzero_assignment_size":sum(v!=0 for v in values.values()),
            "proves_zero_multiplier_optimal":scale==1,
            "construction":"target sign(c)*radii*scale; shared nontarget loops zero; "
                           "distribute each row deficit among private nontarget children proportional to its absolute capacity"}


def main():
    cases = [(12,1,"overlap",0,F(1,4)), (12,1,"curvature",0,F(1,16)),
             (24,2,"overlap",0,F(1,4)), (16,1,"curvature",1,F(1,16))]
    full,summaries = [],[]
    for length,side,kind,j,z in cases:
        s = 2**j
        cap = budget_cap(j,kind,"linear")
        row = signed_row(s,kind,cap,z)
        raw = expand_raw(row,1,F(1))
        reader = canonical_reader(length,side)
        objective = objective_for(reader,raw)
        beta_actual = F("2.510363") if side==2 else F("2.299188")
        for beta in (F(1,8),beta_actual):
            det = certify(objective,beta,detailed=True)
            # One check of orientation/normalization on each distinct root
            # direction suffices in addition to the exact residual identity.
            representatives = {}
            for term in det["multipliers"]:
                rooted = tuple(term["rooted_path"])
                representatives.setdefault(rooted[0],rooted)
            for word in representatives.values():
                check_haar_derivative(word,reader["periods"])
            primal = primal_certificate(objective,det)
            entry = {"length":length,"native_square_side":side,"kind":kind,"j":j,"z":str(z),
                     "cap":str(cap),"beta":str(beta),"raw_W_coefficients":rational_map(raw),
                     "reader":reader,"objective":objective,"dual":det,"primal":primal}
            summary = {k:entry[k] for k in ("length","native_square_side","kind","j","z","cap","beta")}
            summary.update({k:det[k] for k in ("nonzero_target_terms","rooted_rows","nonzero_residual_terms",
                          "box_zero_multiplier","box_row_multiplier","heatbath_zero_multiplier_upper",
                          "heatbath_row_multiplier_upper","best_of_these_upper")})
            summary.update(primal)
            full.append(entry)
            summaries.append(summary)
            print(length,kind,beta,det["rooted_rows"],det["best_of_these_upper"],
                  primal["feasible_target_value"],flush=True)
    binary = gzip.compress(json.dumps(full,separators=(",",":")).encode(),mtime=0)
    (HERE/"local_loop_certificates.json.gz").write_bytes(binary)
    metadata = {"support":"one anchored spatial site; time support and six plaquette weights match the archive reader",
                "full_certificates":"local_loop_certificates.json.gz","gzip_sha256":sha256(binary).hexdigest(),
                "full_spatial_W2_heatbath_selections":[projected_pair_geometry(l,side)
                                                        for l,side in ((12,1),(24,2),(16,1))],
                "cases":summaries}
    (HERE/"local_loops.json").write_text(json.dumps(metadata,indent=2)+"\n")


if __name__ == "__main__":
    main()
