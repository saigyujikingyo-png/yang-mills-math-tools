"""Add the true plaquette mean and the identity path to both native Gram blocks."""

from fractions import Fraction as F
from math import factorial
import argparse
import gzip
import json

import numpy as np
from scipy.optimize import linprog

from scalar.energy_range_loop_bound import round_up
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, reduced
from scalar.ward_overlap_attack.indirect_thermal import combination, dual_run
from scalar.ward_overlap_attack.shared_dictionary import HERE, pairs, rank_one_row, read_gzip, unpack
from scalar.ward_overlap_attack.shared_joint import OUTPUT as PRIOR, check_duals, conditions, load_native, objectives


ANCHOR=F(17,200)
OUTPUT="shared_anchored_certificate.json.gz"


def tree_rational():
    # The spatial tree has 63 edges per time layer, with 3*64 temporal plaquettes per layer.
    # p_t >= 63/(192 beta) log z(beta), z=2 I1(beta)/beta.
    x=ANCHOR*192*BETA/63
    zlo=sum((BETA**2/4)**j/(factorial(j)*factorial(j+1)) for j in range(6))
    eup=sum(x**j/factorial(j) for j in range(9))+x**9/factorial(9)/(1-x/10)
    assert 0<x<1 and zlo>eup
    return {"tree_edges":63,"temporal_plaquettes_per_layer":192,"required_log_z":str(x),
            "z_lower":str(zlo),"exp_required_upper":str(eup),"p_lower":str(ANCHOR),"D_lower":str(ANCHOR**2)}


def blocks(sources,maps,outs):
    temporal=reduced((1,4,-1,-4))
    spatial=reduced((1,2,-1,-2))
    matrices={}
    for name,(b,_,s) in sources.items():
        local={tuple(b["word_table"][i]):maps[name][i] for i in (len(b["word_table"])-2,len(b["word_table"])-1)}
        assert set(local)=={temporal,spatial}
        empty_local=next(iter(unpack(next(row for label,row,_ in s["all_positive_rows"] if label=="identity"))))
        identity=maps[name][empty_local]
        legs=s["source_common_right_block"]
        one=[local[reduced(tuple(t["left_path"]))] for t in legs["six_target_legs"]]
        one.append(local[reduced(tuple(legs["common_right_path"]))])
        assert one[-1]==local[temporal]
        group=[[maps[name][i] for i in row]+[one[j]] for j,row in enumerate(s["seven_path_matrix"])]
        group.append(one+[identity])
        assert group==list(map(list,zip(*group)))
        matrices[name]=group
        mean=combination([(F(z["coefficient"]),{i:F(1)}) for i,z in zip(one,legs["six_target_legs"])])
        expect=(F(1,8),F(4,3)) if name=="M" else (F(-1,72),F(-8,27))
        assert mean=={local[spatial]:expect[0],local[temporal]:expect[1]}
        if "P_t" in outs:
            assert outs["P_t"]=={local[temporal]:F(1)} and outs["P_s"]=={local[spatial]:F(1)}
        outs["P_t"],outs["P_s"]={local[temporal]:F(1)},{local[spatial]:F(1)}
        outs[name+"mean"]=mean
    return matrices,identity


def base_cuts(outs):
    return [("anchored/plaquette_lower",outs["P_t"],ANCHOR),
            ("anchored/right_diagonal_lower",outs["MD"],ANCHOR**2),
            ("anchored/right_minus_tangent",
             combination([(1,outs["MD"]),(-2*ANCHOR,outs["P_t"])]),-ANCHOR**2)]


def propose(matrices,identity,outs,radii,old):
    keys=sorted({entry for matrix in matrices.values() for row in matrix for entry in row})
    index={k:i for i,k in enumerate(keys)}
    masks={ch:np.array([[index[k] for k in row] for row in matrix]) for ch,matrix in matrices.items()}
    limits=[(-float(radii[k]),float(radii[k])) for k in keys]
    limits[index[identity]]=(1,1)
    for comp,low in (("P_t",ANCHOR),("MD",ANCHOR**2)):
        i=index[next(iter(outs[comp]))]
        limits[i]=(float(low),limits[i][1])
    def dense(row):
        return [float(row.get(k,0)) for k in keys]
    float_rows=[dense(row) for label,row,h in old if "/seven_paths_" in label]
    dual_rays={}
    for ch,matrix in matrices.items():
        for j in range(7):
            for n in (-4,-1,1,4):
                vec=[0]*8
                vec[j]=4
                vec[-1]=n
                v=tuple(vec)
                row=rank_one_row(matrix,v)
                dual_rays[ch,v]=row
                float_rows.append(dense(row))
    targets=[outs["MN"],outs["EN"],combination([(-1,outs["MS"]),(-1,outs["ES"])]),
             combination([(1,outs["MS"]),(1,outs["ES"])]),
             combination([(-1,outs["ES"])]),combination([(-1,outs["MS"])])]
    for target in targets:
        for iteration in range(180):
            fit=linprog(-np.asarray(dense(target)),A_ub=-np.asarray(float_rows),b_ub=[2e-8]*len(float_rows),
                        bounds=limits,method="highs")
            if not fit.success:
                # Separation only proposes legal integer vectors. All retained physical rows
                # below use the exact zero right side, including after a numerical stop.
                break
            added=0
            for ch,mask in masks.items():
                eigen,vectors=np.linalg.eigh(fit.x[mask])
                for val,vec in zip(eigen,vectors.T):
                    if val>=-7e-6:
                        continue
                    v=tuple(int(x) for x in np.rint(vec*262144))
                    if next(z for z in v if z)<0:
                        v=tuple(-z for z in v)
                    if (ch,v) in dual_rays:
                        continue
                    row=rank_one_row(matrices[ch],v)
                    dual_rays[ch,v]=row
                    float_rows.append(dense(row))
                    added+=1
            if not added:
                break
    return list(dual_rays)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    s,maps,_,raw,_,_=load_native()
    cuts,mirrors,outs,radii,_,_=conditions(s,maps)
    prior=read_gzip(PRIOR)
    projected=[(unpack(q["row"]),unpack(q["from_raw"]),q["direct"]) for q in prior["joint_projection"]]
    matrices,identity=blocks(s,maps,outs)
    init=base_cuts(outs)
    tree=tree_rational()
    spec=objectives() | {"-D":{"MD":-1},"-p_t":{"P_t":-1},
                         "-mean_M":{"Mmean":-1},"mean_M":{"Mmean":1},"mean_E":{"Emean":1},"-mean_E":{"Emean":-1}}
    if args.verify:
        certificate=read_gzip(OUTPUT)
        assert certificate["tree_rational"]==tree and certificate["native_matrices"]==matrices
        rays=certificate["integer_rays"]
    else:
        rays=propose(matrices,identity,outs,radii,cuts)
    additional=init+[(f"anchored/{ch}_Gram_{j}",rank_one_row(matrices[ch],v),F(0)) for j,(ch,v) in enumerate(rays)]
    cuts+=additional
    if args.verify:
        assert certificate["additional_rows"]==[[k,pairs(row),str(h)] for k,row,h in additional]
        check_duals(certificate["support_duals"],spec,outs,radii,raw,mirrors,cuts)
        print("verified anchored",len(rays),"integer rays",len(spec),"joint supports",flush=True)
        return
    duals={}
    print("same native words and original equations,",len(rays),"new integer Gram directions",flush=True)
    for name,components in spec.items():
        t=combination([(F(c),outs[k]) for k,c in components.items()])
        proposed=dual_run(t,radii,raw,projected,mirrors,cuts,2**29)
        old=prior["support_duals"].get(name)
        duals[name]=old if old and F(old["upper_exact"])<F(proposed["upper_exact"]) else proposed
        print(name,duals[name]["upper_round_up"],flush=True)
    check_duals(duals,spec,outs,radii,raw,mirrors,cuts)
    summary={"periods":PERIODS,"beta":str(BETA),"source_plaquette_means":{"temporal":list(outs["P_t"]),"spatial":list(outs["P_s"])},
             "tree_plaquette_lower":str(ANCHOR),"right_diagonal_lower":str(ANCHOR**2),"signed_M_one_point":pairs(outs["Mmean"]),
             "signed_E_one_point":pairs(outs["Emean"]),"native_norm_word_count":20,"original_equations":len(raw),
             "projected_rank":len(projected),"eight_path_integer_rays":len(rays),"total_positive_rows":len(cuts),
             "supports_rounded_up":{k:d["upper_round_up"] for k,d in duals.items()}}
    result={"summary":summary,"tree_rational":tree,"integer_rays":rays,"native_matrices":matrices,
            "additional_rows":[[k,pairs(row),str(h)] for k,row,h in additional],"objectives":spec,"support_duals":duals}
    (HERE/OUTPUT).write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
    (HERE/"shared_anchored.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("wrote",OUTPUT,flush=True)


if __name__=="__main__":
    main()
