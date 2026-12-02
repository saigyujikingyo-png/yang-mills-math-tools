"""Joint rational loop/thermal cuts and a positive two-level thermal witness."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import gzip
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from scalar.energy_range_loop_bound import bessel_upper, heatbath_edges, round_up
from scalar.energy_range_wilson_loops import connector, parse_reader
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, RAW, echelon, glue, reader, submul


HERE=Path(__file__).resolve().parent
TIMES=range(2,11)


def compile_times(channel):
    _,periods,left,right=parse_reader(reader(channel))
    data={k:defaultdict(F) for k in TIMES}
    for d in product(range(4),repeat=3):
        for k in TIMES:
            for ob,a,wa in left:
                for pb,b,wb in right:
                    end=tuple(x+y for x,y in zip(pb,(*d,0)))
                    route=connector(ob,end,k,periods)
                    for word in glue(a,b,route):
                        data[k][word]+=wa*wb/2
    return {k:{w:v for w,v in row.items() if v} for k,row in data.items()}


def combination(items):
    result={}
    for factor,row in items:
        if factor:
            submul(result,row,-factor)
    return result


def transfer_certificate(channel):
    h=defaultdict(F)
    for k,v in RAW.items():
        for j in (int(k)-2,10-int(k)):
            h[j]+=v
    left=combination([(F(1,4),{0:F(1),8:F(1)}),(-1,h)])
    right=defaultdict(F)
    for j,v in enumerate((6,26,97,30)):
        for i in range(2*j+1):
            right[4-j+i]+=F(v,12)*comb(2*j,i)*(-1)**i
    assert left=={k:v for k,v in right.items() if v}
    l1=sum(abs(F(t["weight"])) for t in reader(channel)["left"])
    amplitude=64*l1*l1*bessel_upper(6*BETA)**2
    return amplitude


def discrete_time_certificate():
    unit=lambda k:{k:F(1)}
    second=lambda k:combination([(1,unit(k)),(-2,unit(k+1)),(1,unit(k+2))])
    certificate=combination([(1,RAW),(F(8,9),unit(7)),(F(23,36),second(2)),
        (F(34,9),second(3)),(F(4,3),second(5)),
        (F(20,9),combination([(1,unit(5)),(-1,unit(7))]))])
    assert certificate=={2:F(8,9)}


def sparse_matrix(rows,ids):
    index={w:i for i,w in enumerate(ids)}
    r,c,data=[],[],[]
    for j,row in enumerate(rows):
        for w,v in row.items():
            r.append(j); c.append(index[w]); data.append(float(v))
    return coo_matrix((data,(r,c)),shape=(len(rows),len(ids))).tocsr()


def dual_run(target,radii,raw,projected,mirrors,cuts,denominator=65536):
    ids=sorted(radii)
    eq=[r for r,_,_ in projected]+[r for _,r in mirrors]
    result=linprog([-float(target.get(w,0)) for w in ids],
        A_ub=-sparse_matrix([r for _,r,_ in cuts],ids), b_ub=[-float(h) for _,_,h in cuts],
        A_eq=sparse_matrix(eq,ids),b_eq=[0.]*len(eq),
        bounds=[(-float(radii[w]),float(radii[w])) for w in ids],method="highs")
    if not result.success:
        raise ValueError(result.message)
    ys=[max(F(),F(float(-y)).limit_denominator(denominator)) for y in result.ineqlin.marginals]
    multipliers=[F(float(v)).limit_denominator(denominator) for v in result.eqlin.marginals]
    raw_y=defaultdict(F)
    for y,(_,pr,_) in zip(multipliers,projected):
        if y:
            for i,v in pr.items():
                raw_y[i]+=y*v
    mirror_y=multipliers[len(projected):]
    residual=combination([(1,target),*((y,raw[i]) for i,y in raw_y.items()),
                          *((y,r) for (_,r),y in zip(mirrors,mirror_y)),
                          *((y,r) for (_,r,h),y in zip(cuts,ys))])
    assert set(residual)<=set(ids)
    constant=-sum(y*h for y,(_,r,h) in zip(ys,cuts))
    upper=constant+sum(abs(v)*radii[w] for w,v in residual.items())
    assert float(upper)+1e-7>=-result.fun
    return {"upper_exact":str(upper),"upper_round_up":round_up(upper),
        "float_proposal_primal_value":float(-result.fun),"residual_word_count":len(residual),
        "offset_exact":str(constant),
        "raw_loop_equality_multipliers":[[i,str(v)] for i,v in sorted(raw_y.items()) if v],
        "mirror_equality_multipliers":{k:str(v) for (k,r),v in zip(mirrors,mirror_y) if v},
        "positive_cut_multipliers":{k:str(v) for (k,r,h),v in zip(cuts,ys) if v}}


def pure_pair_witness(rows,target,outer,inner,counts,raw,amplitude):
    # The pure pair has positive mass gap log(16) and includes both thermal directions.
    x=F(1,16)
    readings={k:x**(k-2)+x**(10-k) for k in TIMES}
    assert sum(v*readings[k] for k,v in RAW.items())>0
    small={}
    for k in TIMES:
        vec=dict(rows[k])
        for w in sorted(inner):
            if w in vec:
                submul(vec,inner[w][0],vec[w])
        desired=readings[k]
        while vec:
            w=min(vec)
            v=vec[w]
            if w not in small:
                small[w]=({j:u/v for j,u in vec.items()},desired/v)
                break
            base,rhs=small[w]
            submul(vec,base,v)
            desired-=v*rhs
        if not vec:
            assert not desired, "the requested two-level moment curve is excluded"
    witness={}
    for w in sorted(small,reverse=True):
        vec,rhs=small[w]
        v=rhs-sum(c*witness.get(j,0) for j,c in vec.items() if j!=w)
        if v:witness[w]=v
    def backsolve(basis,order):
        for w in order:
            vec=basis[w][0]
            v=-sum(c*witness.get(j,0) for j,c in vec.items() if j!=w)
            if v:witness[w]=v
    backsolve(inner,sorted(inner,reverse=True))
    backsolve(outer,sorted(outer,key=lambda w:(counts[w],w),reverse=True))
    for row in raw:
        assert sum(v*witness.get(w,0) for w,v in row.items())==0
    for k,row in rows.items():
        assert sum(v*witness.get(w,0) for w,v in row.items())==readings[k]
    scale=min(bessel_upper(6*BETA)**2/max(abs(v) for v in witness.values()),amplitude/readings[2])
    value=sum(v*witness.get(w,0) for w,v in target.items())*scale
    assert value==scale*sum(v*readings[k] for k,v in RAW.items()) and value>0
    exact={k:scale*v for k,v in readings.items()}
    assert all(v>0 for v in exact.values())
    assert all(exact[k]+exact[k+2]>2*exact[k+1] for k in range(2,9))
    assert all(exact[k]==exact[12-k] for k in TIMES)
    assert value<=(exact[2]-exact[6])/4 and exact[2]<=amplitude
    return {"X":str(x),"rank_of_nine_time_functionals_modulo_raw_equations":len(small),
            "thermal_pair_weight_exact":str(scale),"target_positive_exact":str(value),
            "target_positive":float(value),"W_readings":{k:str(v) for k,v in exact.items()},
            "nonzero_word_count":len(witness),
            "word_values_before_single_scale":[[w,str(v)] for w,v in sorted(witness.items()) if v],
            "other_nonempty_words_zero_and_empty_loop_one":True}


def run(cert,patch):
    channel=cert["summary"]["channel"]
    by_word=compile_times(channel)
    needed={w for row in by_word.values() for w in row}
    words=cert["word_table"]
    ids={}
    for i,word in enumerate(words):
        key=tuple(word)
        if key in needed:ids[key]=i
    added=[]
    for w in sorted(needed-ids.keys()):
        ids[w]=len(words)+len(added); added.append(w)
    word_by_id=lambda w: words[w] if w<len(words) else added[w-len(words)]
    W={t:{ids[w]:v for w,v in row.items()} for t,row in by_word.items()}
    target={k:F(v) for k,v in cert["target"]}
    assert combination([(v,W[k]) for k,v in RAW.items()])==target
    aug=set(target)|{w for row in W.values() for w in row}|set(patch["additional_target_dictionary_ids"])
    raw=[dict(r["entries"]) for r in cert["raw_rows"]]
    direct={i for i,r in enumerate(raw) if set(r)<=aug}
    outer,inner,pr,counts=echelon(raw,aug,direct)
    mirrors=[(f"W({k})-W({12-k})",combination([(1,W[k]),(-1,W[12-k])])) for k in range(2,6)]
    mirrors=[entry for entry in mirrors if entry[1]]
    cuts=[(f"W({k})",W[k],F()) for k in TIMES]
    cuts.extend((f"d2W({k})",combination([(1,W[k]),(-2,W[k+1]),(1,W[k+2])]),F()) for k in range(2,9))
    a=bessel_upper(6*BETA)
    radii={k:a**len(heatbath_edges(word_by_id(k),PERIODS)) for k in aug}
    amp=transfer_certificate(channel)
    simple=dual_run(target,radii,raw,pr,mirrors,cuts)
    stronger=cuts+[
        ("W2_heatbath_cap",{w:-v for w,v in W[2].items()},-amp),
        ("one_quarter_W2_minus_W6_minus_L",combination([(F(1,4),W[2]),(F(-1,4),W[6]),(-1,target)]),F())]
    all_cuts=dual_run(target,radii,raw,pr,mirrors,stronger)
    w2_res=combination([(1,W[2]),*((4*F(y),raw[i]) for i,y in all_cuts["raw_loop_equality_multipliers"])])
    assert set(w2_res)<=aug
    w2_upper=sum(abs(v)*radii[w] for w,v in w2_res.items())
    w2_box=sum(abs(v)*radii[w] for w,v in W[2].items())
    witness=pure_pair_witness(W,target,outer,inner,counts,raw,amp)
    assert 0<F(witness["target_positive_exact"])<=F(all_cuts["upper_exact"])<=F(simple["upper_exact"])
    return {"channel":channel,"periods":PERIODS,"beta":str(BETA),"additional_word_table":added,
            "feasibility_scope":"generated single-trace equations, loop radii and nine scalar thermal readings",
            "open_path_Gram_included":False,"separate_open_path_audit":"../overlap_path_gram.py",
            "extra_8_ring_patch":patch["additional_target_dictionary_ids"],"joint_dictionary_size":len(aug),
            "raw_loop_equations":len(raw),"full_inner_rank":len(pr),
            "distinct_nontrivial_thermal_mirror_equalities":len(mirrors),
            "W_rows":[[k,[[w,str(v)] for w,v in sorted(row.items())]] for k,row in sorted(W.items())],
            "positive_W_cuts":9,"positive_second_difference_cuts":7,
            "W2_after_cubic_word_boxing_exact":str(w2_box),
            "W2_using_four_times_stronger_raw_multipliers_exact":str(w2_upper),
            "W2_raw_multipliers_with_SD_roots":sum(cert["raw_rows"][i]["SD_root"] is not None
                                  for i,y in all_cuts["raw_loop_equality_multipliers"]),
            "all_indirect_plus_W_and_second_differences":simple,
            "with_W2_heat_and_paired_transfer_barrier":all_cuts,
            "elementary_transfer_and_heat_upper":round_up(amp/4),
            "positive_two_level_witness":witness}


def main():
    discrete_time_certificate()
    with gzip.open(HERE/"indirect_certificate.json.gz","rt") as fp: certs=json.load(fp)
    patches=json.loads((HERE/"indirect_dynamic.json").read_text())
    output=[]
    for cert,patch in zip(certs,patches):
        record=run(cert,patch["dynamical_patch"])
        output.append(record)
        print(record["channel"],record["all_indirect_plus_W_and_second_differences"]["upper_round_up"],
              record["with_W2_heat_and_paired_transfer_barrier"]["upper_round_up"],
              record["positive_two_level_witness"]["target_positive"],flush=True)
    (HERE/"indirect_thermal_certificate.json.gz").write_bytes(
        gzip.compress(json.dumps(output,separators=(",",":")).encode(),mtime=0))
    summary=[]
    for r in output:
        wit=r["positive_two_level_witness"]
        summary.append({k:r[k] for k in ("channel","periods","beta","joint_dictionary_size","raw_loop_equations",
                           "full_inner_rank","distinct_nontrivial_thermal_mirror_equalities",
                           "positive_W_cuts","positive_second_difference_cuts","elementary_transfer_and_heat_upper")}
            | {"W_and_d2_upper":r["all_indirect_plus_W_and_second_differences"]["upper_round_up"],
               "all_constraints_upper":r["with_W2_heat_and_paired_transfer_barrier"]["upper_round_up"],
               "surviving_pair_exact":wit["target_positive_exact"],"surviving_pair_value":wit["target_positive"],
               "moment_rank":wit["rank_of_nine_time_functionals_modulo_raw_equations"],
               "pure_pair_X":wit["X"],"witness_nonzero_words":wit["nonzero_word_count"]})
        summary[-1].update({"W2_with_cubic_word_boxes":round_up(F(r["W2_after_cubic_word_boxing_exact"])),
                "W2_with_projected_loop_rows":round_up(F(r["W2_using_four_times_stronger_raw_multipliers_exact"])),
                "nonzero_W2_SD_multipliers":r["W2_raw_multipliers_with_SD_roots"],
                "feasibility_scope":r["feasibility_scope"],"open_path_Gram_included":False,
                "separate_open_path_audit":r["separate_open_path_audit"]})
    (HERE/"indirect_thermal.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    main()
