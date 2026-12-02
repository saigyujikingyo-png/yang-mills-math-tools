"""Inspect a two-root dynamical projection and the periodic geometry of S0."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import gzip
import json

from scalar.energy_range_loop_bound import bessel_upper, heatbath_edges, round_up, sd_row
from scalar.ward_overlap_attack.indirect import (BETA, PERIODS, echelon, merged, normalize,
                                                reduced, submul, upper_with_constraints)


HERE=Path(__file__).resolve().parent


def periodic_record(words,components):
    net=Counter()
    contact=Counter()
    for w in components:
        point=[0]*4
        low=point.copy()
        high=point.copy()
        for step in words[w]:
            d=abs(step)-1
            point[d]+=1 if step>0 else -1
            low[d]=min(low[d],point[d])
            high[d]=max(high[d],point[d])
        assert all(x%period==0 for x,period in zip(point,PERIODS))
        net[tuple(x//period for x,period in zip(point,PERIODS))]+=1
        contact[(any(high[d]-low[d]>=PERIODS[d] for d in range(3)),
                 high[3]-low[3]>=PERIODS[3])]+=1
    return {"total_net_winding_vectors":{str(k):v for k,v in net.items()},
            "lifted_span_at_least_one_spatial_period":sum(v for (s,t),v in contact.items() if s),
            "lifted_span_at_least_one_temporal_period":sum(v for (s,t),v in contact.items() if t)}


def find_patch(records,target,words):
    sd=[(i,dict(r["entries"])) for i,r in enumerate(records) if r["SD_root"]]
    frequency=Counter(w for _,r in sd for w in r if w not in target)
    groups=defaultdict(list)
    for i,r in sd:
        for w in r:
            if 2<=frequency[w]<=4:
                groups[w].append(i)
    rows=dict(sd)
    centers={i:reduced(tuple(records[i]["SD_root"])) for i,r in sd}
    best=None
    total=0
    for w,group in groups.items():
        for i,j in combinations(group,2):
            if centers[i]==centers[j]:
                continue
            a,b=rows[i],rows[j]
            r=merged([(c,b[w]*v) for c,v in a.items()]+[(c,-a[w]*v) for c,v in b.items()])
            inner=[v for v,c in r if v in target]
            if len(inner)<2:
                continue
            if not {centers[i],centers[j]}<=set(tuple(words[k]) for k in inner):
                continue
            extra=[v for v,c in r if v not in target]
            key=(len(extra),len(r),i,j,w)
            total+=1
            if best is None or key<best[0]:
                best=(key,r)
    if best is None:
        return {"candidate_pairs_with_distinct_centers_and_two_surviving_target_centers":0}
    (m,size,i,j,w),r=best
    a,b=rows[i],rows[j]
    factors=(b[w],-a[w])
    raw=defaultdict(int)
    for line,factor in zip((a,b),factors):
        for k,c in line.items():
            raw[k]+=factor*c
    assert not raw[w] and normalize(raw)==r
    # The coefficient ratio truly depends on beta, which is checked for the same two literal roots.
    beta2=F(1,8)
    words2={}
    for k,rawid in enumerate((i,j)):
        native=sd_row(tuple(records[rawid]["SD_root"]),beta2,PERIODS)
        words2[k]=dict(merged((reduced(a),int(c*beta2.denominator)) for a,c in native.items()))
    aw,bw=words2[0],words2[1]
    external=tuple(words[w])
    rr=merged([(k,bw[external]*v) for k,v in aw.items()]+[(k,-aw[external]*v) for k,v in bw.items()])
    base=normalize({tuple(words[k]):v for k,v in r})
    assert rr!=base and {k for k,v in rr}=={k for k,v in base}
    # The unscaled difference of these two literal SD rows is affine in beta.
    # The original center coefficients are constant. Its values at 0 and 1
    # therefore determine the displayed relation for all Wilson couplings.
    ratios=[]
    for beta in (F(0),F(1)):
        actual=defaultdict(F)
        for index,sign in ((i,1),(j,-1)):
            for item,val in sd_row(tuple(records[index]["SD_root"]),beta,PERIODS).items():
                actual[reduced(item)]+=sign*val
        expected={tuple(words[k]):F(v)*(1 if k in target else beta/BETA) for k,v in r}
        anchor=next(k for k,v in expected.items() if v)
        ratio=actual[anchor]/expected[anchor]
        ratios.append(ratio)
        assert ratio and all(actual.get(k,0)==ratio*expected.get(k,0)
                             for k in actual.keys()|expected.keys())
    assert ratios[0]==ratios[1]
    removed=sorted(k for k in set(a)|set(b) if k not in target and not raw[k])
    return {"candidate_shared_pivots_with_two_distinct_surviving_target_centers":total,
            "selected_original_SD_row_ids":[i,j],"raw_relative_multipliers":list(factors),
            "removed_external_word_ids":removed,"selected_shared_external_word_id":w,
            "additional_target_dictionary_ids":[k for k,v in r if k not in target],
            "additional_target_dictionary_count":m,"internal_relation":[list(item) for item in r],
            "normalized_relation_changes_at_beta_1_8":True,
            "affine_identity_checked_at_zero_and_one":True,
            "size_after_elimination":size}


def run(cert):
    words=cert["word_table"]
    target={k:F(v) for k,v in cert["target"]}
    patch=find_patch(cert["raw_rows"],target,words)
    report={"channel":cert["summary"]["channel"],"periodic_geometry":periodic_record(words,target),
            "dynamical_patch":patch}
    if not patch.get("internal_relation"):
        return report
    residual=dict(target)
    for u,r in zip(cert["projected_dual"],cert["projected"]):
        if F(u):
            submul(residual,{k:F(v) for k,v in r["row"]},F(u))
    relation=dict(patch["internal_relation"])
    a=bessel_upper(6*BETA)
    radius=lambda k:a**len(heatbath_edges(words[k],PERIODS))
    weighted=sorted((residual.get(k,F())/value,abs(value)*radius(k)) for k,value in relation.items())
    mass=sum(v for x,v in weighted)
    total=F()
    for center,wgt in weighted:
        total+=wgt
        if 2*total>=mass:
            break
    before=F(cert["exact_upper_with_indirect"])
    after=before+sum((abs(residual.get(k,0)-center*c)-abs(residual.get(k,0)))*radius(k)
                     for k,c in relation.items())
    assert after<=before
    outside_cost=sum(abs(x)*radius(k) for k,x in relation.items() if k not in target)
    inside_cost=sum(abs(x)*radius(k) for k,x in relation.items() if k in target)
    patch.update({"additional_row_median_dual":str(center),"new_upper_exact":str(after),
                  "new_upper":round_up(after),"strictly_improves_previous_fixed_dual":after<before})
    patch["capacity_of_eight_auxiliaries_relative_to_two_target_columns"]=str(outside_cost/inside_cost)
    patch["triangle_inequality_prevents_improvement_for_any_old_dual"]=outside_cost>=inside_cost
    aug=dict(target)
    for k in patch["additional_target_dictionary_ids"]:
        aug[k]=F()
    raw=[dict(r["entries"]) for r in cert["raw_rows"]]
    direct_ids={i for i,r in enumerate(raw) if all(w in aug for w in r)}
    _,_,proj,_=echelon(raw,set(aug),direct_ids)
    tr=[r for r,meta in zip(raw,cert["raw_rows"]) if meta["trace"]]
    tr_direct={i for i,r in enumerate(tr) if all(w in aug for w in r)}
    _,_,trproj,_=echelon(tr,set(aug),tr_direct)
    bound,y=upper_with_constraints(aug,{w:radius(w) for w in aug},proj)
    raw_y=defaultdict(F)
    for m,(_,proof,_) in zip(y,proj):
        for k,v in proof.items():
            raw_y[k]+=m*v
    res=dict(target)
    for i,v in raw_y.items():
        if v:
            submul(res,raw[i],v)
    assert set(res)<=set(aug)
    assert sum(abs(v)*radius(w) for w,v in res.items())==bound
    report["projection_of_full_generated_system_on_eight_more_words"]={
        "dictionary_size":len(aug),"direct_independent":sum(d for _,_,d in proj),
        "projected_independent":len(proj),"trace_only_projected_independent":len(trproj),
        "genuinely_dynamical_projected_rank":len(proj)-len(trproj),
        "upper_exact":str(bound),"upper_round_up":round_up(bound),
        "raw_dual_multipliers":[[k,str(v)] for k,v in sorted(raw_y.items()) if v],
        "surviving_residual_words":len(res),"strictly_improves_original_S0_upper":bound<before}
    return report


def main():
    with gzip.open(HERE/"indirect_certificate.json.gz","rt") as inp:
        certs=json.load(inp)
    result=[]
    for cert in certs:
        rec=run(cert)
        result.append(rec)
        print(rec["channel"],rec["periodic_geometry"],rec["dynamical_patch"].get("additional_target_dictionary_count"),flush=True)
    (HERE/"indirect_dynamic.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
