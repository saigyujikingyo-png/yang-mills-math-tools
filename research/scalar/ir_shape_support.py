"""Project the three-time comparison onto the two-link, tree-anchored Wilson dictionary."""
from fractions import Fraction as F
import argparse
import gzip
import json
from pathlib import Path

from .ir_two_link_window import thermal_window
from .ward_overlap_attack.indirect_thermal import combination, dual_run
from .ward_overlap_attack.shared_anchored import OUTPUT as ANCHORED
from .ward_overlap_attack.shared_dictionary import read_gzip, unpack
from .ward_overlap_attack.shared_joint import OUTPUT as JOINT, check_duals, conditions, load_native, remap
from .ward_overlap_attack.shared_two_link import OUTPUT as TWO_LINK


def analyze(destination, verify):
    sources,maps,_,raw,_,_ = load_native()
    cuts,mirrors,outs,radii,_,_ = conditions(sources,maps)
    anchored,previous,joint = (read_gzip(name) for name in (ANCHORED,TWO_LINK,JOINT))
    cuts.extend((k,unpack(row),F(h)) for k,row,h in anchored["additional_rows"])
    cuts.extend((k,unpack(row),F(h)) for k,row,h in previous["five_new_positive_rows"])
    projected = [(unpack(q["row"]),unpack(q["from_raw"]),q["direct"]) for q in joint["joint_projection"]]
    w=thermal_window()
    m,delta,weight = F(w["midpoint"]),F(w["direct_residual_allowance"]),F(w["signed_multiplier"])
    spec = {}
    extra = []
    for name in ("M","E"):
        periods = {k:remap(unpack(row),maps[name]) for k,row in sources[name][1]["W_rows"]}
        h = combination([(1,periods[3]),(-2*m,periods[2]),(m*m-delta,outs[name+"W1"])])
        key = name+"H_minus_delta_W1"
        outs[key] = h
        spec[key] = {key:1}
        spec["minus_"+key] = {key:-1}
        extra.append(("shape/"+name,combination([(1,h),(-weight,outs[name+"L"])]),F(0)))
    spec["L_E"] = {"EL":1}
    all_cuts = cuts+extra
    metadata = {
        "base": "two_link",
        "raw_rows": len(raw),
        "projection_rank": len(projected),
        "shape_theorem": [str(m), str(delta), str(weight)],
        "initial_E_upper": previous["support_duals"]["L_E"]["upper_exact"],
        "objectives": spec,
    }
    if verify:
        with gzip.open(verify, "rt") as archive:
            record = json.load(archive)
        assert all(record[key] == value for key, value in metadata.items())
        assert set(record["support_duals"]) == set(spec)
        check_duals(record["support_duals"], spec, outs, radii, raw, mirrors, all_cuts)
        for name, dual in record["support_duals"].items():
            print(name, dual["upper_round_up"])
        return
    duals={}
    for name,components in spec.items():
        objective = combination([(F(c),outs[k]) for k,c in components.items()])
        duals[name] = dual_run(objective,radii,raw,projected,mirrors,all_cuts,2**29)
        if name=="L_E":
            old=previous["support_duals"][name]
            if F(old["upper_exact"]) < F(duals[name]["upper_exact"]):
                duals[name]=old
        print(name,duals[name]["upper_round_up"],flush=True)
    check_duals(duals,spec,outs,radii,raw,mirrors,all_cuts)
    if destination:
        record = dict(metadata, support_duals=duals)
        destination.write_bytes(gzip.compress(json.dumps(record,separators=(",",":")).encode(),mtime=0))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    files = parser.add_mutually_exclusive_group()
    files.add_argument("--output", type=Path, help="write the five reconstructed support bounds")
    files.add_argument("--verify", type=Path, help="check archived multipliers against the original equations")
    args = parser.parse_args()
    analyze(args.output, args.verify)
