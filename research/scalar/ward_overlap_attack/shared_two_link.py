"""Append the two-link plaquette-pair amplitudes to the joint tree-anchored certificate."""

from fractions import Fraction as F
import argparse
import gzip
import json

from scalar.energy_range_loop_bound import round_up
from scalar.ir_two_link_window import adjacent_bounds, geometry
from scalar.dyadic_thermal_single_link import shifted_budget
from scalar.two_link_transverse_sharp import bounds as transverse_endpoints
from scalar.ward_overlap_attack.adjacent import grouped
from scalar.ward_overlap_attack.indirect import BETA, PERIODS
from scalar.ward_overlap_attack.indirect_thermal import combination, dual_run
from scalar.ward_overlap_attack.shared_anchored import OUTPUT as ANCHORED, blocks
from scalar.ward_overlap_attack.shared_dictionary import ALPHA, HERE, pairs, read_gzip, unpack
from scalar.ward_overlap_attack.shared_joint import OUTPUT as JOINT, check_duals, conditions, load_native


OUTPUT="shared_two_link_certificate.json.gz"
FINAL_OUTPUT="shared_transverse_certificate.json.gz"
COEFFICIENTS={"M":(1,0),"E":(0,1),"M-E":(1,-1),"M+E":(1,1),"E+A/4":(F(1,4),F(3,4))}


def amplitude_proof(outs,transverse=False):
    source=adjacent_bounds()
    source["periods"]=list(source["periods"])
    radius=F(source["absolute_centered_conditional_upper"])
    second=F(source["centered_square_upper"])
    original_scope="two_link"
    if transverse:
        sharp=json.loads((HERE/"two_link_transverse_bounds.json").read_text())
        u,l=transverse_endpoints(BETA)
        assert u==F(sharp["positive"]) and l==F(sharp["negative_absolute"])
        center=F(sharp["center"])
        radius,second=max(u-center,l+center),shifted_budget(BETA,center)
        assert radius==F(sharp["radius"]) and second==F(sharp["second"])
        original_scope="transverse"
    m,e=[grouped(ch,tuple(PERIODS),1) for ch in ("mixed","shear")]
    cert={}
    rows=[]
    for name,(a,b) in COEFFICIENTS.items():
        weights=combination([(a,m),(b,e)])
        assert sum(weights.values())==0
        distinct=sum(abs(c) for key,c in weights.items() if geometry(key) is not None)
        positive=sum(max(0,c) for key,c in weights.items() if geometry(key) is None)
        cap=distinct*radius**2+positive*second
        original={"M":"mixed","E":"shear_alone","E+A/4":"shear_via_scalar"}.get(name)
        if transverse:
            key={"M":"mixed","E":"shear","M-E":"mixed-shear","M+E":"mixed+shear","E+A/4":"shear+scalar/4"}[name]
            assert cap==F(sharp["caps"][key]["W1_upper"])
        elif original:
            assert cap==F(source["amplitudes"][original]["W1_upper"])
        cert[name]={"native_coefficients":[str(a),str(b)],"distinct_l1":str(distinct),"coincident_positive":str(positive),
                    "W1_upper_exact":str(cap),"W1_upper_round_up":round_up(cap),"L_transfer_upper":round_up(ALPHA*cap)}
        rows.append((f"{original_scope}/{name}",combination([(-a,outs["MW1"]),(-b,outs["EW1"])]),-cap))
    proof={"source_exact":source,"five_native_source_amplitudes":cert}
    if transverse:
        proof["transverse_exact"]=sharp
    return proof,rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    parser.add_argument("--transverse",action="store_true")
    args=parser.parse_args()
    s,maps,_,raw,_,_=load_native()
    cuts,mirrors,outs,radii,_,_=conditions(s,maps)
    joint=read_gzip(JOINT)
    anchored=read_gzip(ANCHORED)
    assert blocks(s,maps,outs)[0]==anchored["native_matrices"]
    cuts += [(k,unpack(row),F(h)) for k,row,h in anchored["additional_rows"]]
    earlier_result=anchored
    output_name=OUTPUT
    summary_name="shared_two_link.json"
    if args.transverse:
        previous,previous_rows=amplitude_proof(outs)
        earlier_result=read_gzip(OUTPUT)
        assert previous==earlier_result["native_amplitude_proof"]
        cuts+=previous_rows
        output_name=FINAL_OUTPUT
        summary_name="shared_transverse.json"
    proof,extra=amplitude_proof(outs,args.transverse)
    cuts+=extra
    spec=anchored["objectives"]
    if args.verify:
        final=read_gzip(output_name)
        assert proof==final["native_amplitude_proof"]
        assert [[k,pairs(row),str(h)] for k,row,h in extra]==final["five_new_positive_rows"]
        check_duals(final["support_duals"],spec,outs,radii,raw,mirrors,cuts)
        print("verified",len(extra),"native two-link amplitudes and",len(spec),"rational supports",flush=True)
        return
    projected=[(unpack(q["row"]),unpack(q["from_raw"]),q["direct"]) for q in joint["joint_projection"]]
    duals={}
    for name,components in spec.items():
        t=combination([(F(c),outs[k]) for k,c in components.items()])
        proposal=dual_run(t,radii,raw,projected,mirrors,cuts,2**29)
        earlier=earlier_result["support_duals"][name]
        duals[name]=proposal if F(proposal["upper_exact"])<F(earlier["upper_exact"]) else earlier
        print(name,duals[name]["upper_round_up"],flush=True)
    check_duals(duals,spec,outs,radii,raw,mirrors,cuts)
    summary={"periods":PERIODS,"beta":str(BETA),"original_loop_equalities":len(raw),"projected_rank":len(projected),
             "native_norm_words":20,"active_words":len(radii),"total_positive_rows":len(cuts),
             "distinct_plaquette_orbits_with_two_isolated_pairs":proof["source_exact"]["distinct_pairs_certified"],
             "native_amplitudes":{n:{k:q[k] for k in ("distinct_l1","coincident_positive","W1_upper_round_up","L_transfer_upper")}
                                  for n,q in proof["five_native_source_amplitudes"].items()},
             "support_rounded_up":{k:d["upper_round_up"] for k,d in duals.items()},
             "uses_two_link":{k:[z for z in d["positive_cut_multipliers"] if z.startswith(("two_link/","transverse/"))] for k,d in duals.items()}}
    result={"summary":summary,"native_amplitude_proof":proof,"five_new_positive_rows":[[k,pairs(row),str(h)] for k,row,h in extra],
            "objectives":spec,"support_duals":duals}
    (HERE/output_name).write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
    (HERE/summary_name).write_text(json.dumps(summary,indent=2)+"\n")
    print("wrote",output_name,flush=True)


if __name__=="__main__":
    main()
