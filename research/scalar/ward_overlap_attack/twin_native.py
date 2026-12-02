"""Lift both calibrated two-arc moment spectra into the fixed native 3978-row model."""

from fractions import Fraction as F
import argparse
import gzip
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import hstack

from scalar.ir_two_link_window import moment_twins
from scalar.ir_shared_path import half_pair
from scalar.overlap_path_gram import in_half
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, echelon, reduced, submul
from scalar.ward_overlap_attack.indirect_thermal import combination, dual_run, sparse_matrix
from scalar.ward_overlap_attack.shared_dictionary import HERE, RADIUS, pairs, read_gzip, selected_steps, unpack
from scalar.ward_overlap_attack.shared_joint import check_duals, conditions, load_native, remap
from scalar.ward_overlap_attack.shared_anchored import blocks


OUTPUT="twin_native_certificate.json.gz"
TRANSLATED="twin_native_translated_certificate.json.gz"
AMPLITUDE=F(1,16)
SEPARATOR=F(1,96)
LOG_CONVEX_LOWER=F(1,72)*(F(1,72)/F(1,40))**2


def dot(row,values):
    return sum(c*values.get(i,0) for i,c in row.items())


def load_model():
    src,maps,origins,raw,_,_=load_native()
    cuts,mirrors,outs,radii,_,_=conditions(src,maps)
    anchored=read_gzip("shared_anchored_certificate.json.gz")
    matrices,identity=blocks(src,maps,outs)
    assert matrices==anchored["native_matrices"]
    for cert,field in ((anchored,"additional_rows"),(read_gzip("shared_two_link_certificate.json.gz"),"five_new_positive_rows"),
                       (read_gzip("shared_transverse_certificate.json.gz"),"five_new_positive_rows")):
        cuts.extend((k,unpack(row),F(h)) for k,row,h in cert[field])
    assert len(cuts)==3978 and len(raw)==105704
    w={}
    path_ids={i for matrix in matrices.values() for row in matrix for i in row}
    for ch,(base,thermal,single) in src.items():
        w[ch]={k:remap(unpack(row),maps[ch]) for k,row in thermal["W_rows"]}
        w[ch][1]=outs[ch+"W1"]
        old=single["summary"]["old_cuts"]
        for label,row,h in single["all_positive_rows"][18:old]:
            path_ids.update(maps[ch][i] for i,_ in row)
    words={ch:b["word_table"]+t["additional_word_table"]+s["new_word_table_after_base_and_thermal"]
           for ch,(b,t,s) in src.items()}
    def native(i):
        ch,j=origins[i]
        return tuple(words[ch][j])
    return raw,cuts,mirrors,radii,w,path_ids,identity,native,len(origins)


def translated_geometry(native,count):
    core=(-4,3,4,-3)
    legs=[(-4,)*d+core+(4,)*d for d in range(6)]
    assert all(in_half(q,4,-1) and reduced(q)==reduced(core) for q in legs)
    assert not in_half((-4,)*6+core+(4,)*6,4,-1)
    gram=[[half_pair(p,q,4) for q in legs] for p in legs]
    wanted={word for row in gram for word in row}|{reduced(core)}
    found={}
    for i in range(count):
        word=native(i)
        if word in wanted:
            found[word]=i
    ids=[[found.get(word) for word in row] for row in gram]
    assert ids[1][1]==460029 and ids[2][2]==177071 and found[reduced(core)]==723636
    return {"source_half_paths":[list(q) for q in legs],"one_point_id":found[reduced(core)],"right_Gram_ids":ids,
            "distinct_available_Gram_words":sorted({i for row in ids for i in row if i is not None}),
            "diagonal_missing_depths":[j for j,row in enumerate(ids) if row[j] is None]}


def full_moments(case):
    atoms=[F(v) for v in case["atoms"]]
    probs=[F(v) for v in case["weights"]]
    result={k:sum(q*(x**(k-1)+x**(11-k))/(1+x**10) for x,q in zip(atoms,probs)) for k in range(1,11)}
    assert [result[k] for k in range(1,7)]==list(map(F,case["W_over_W1"]))
    assert all(result[k]**2<=result[k-1]*result[k+1] for k in range(2,10))
    assert result[5]>=LOG_CONVEX_LOWER==F(25,5832)
    return result


def backsolve(basis,pivots,values):
    for i in pivots:
        row,rhs=basis[i]
        v=rhs-sum(c*values.get(k,0) for k,c in row.items() if k!=i)
        if v:
            values[i]=v
        else:
            values.pop(i,None)


def particular(source_conditions,inner,outer,frequency,initial=None):
    secondary={}
    internal=sorted(inner)
    for original,desired in source_conditions:
        vec=dict(original)
        for p in internal:
            if p in vec:
                submul(vec,inner[p][0],vec[p])
        while vec:
            p=min(vec)
            c=vec[p]
            if p not in secondary:
                secondary[p]=({i:v/c for i,v in vec.items()},desired/c)
                break
            row,rhs=secondary[p]
            submul(vec,row,c)
            desired-=c*rhs
        if not vec:
            assert not desired
    values=dict(initial or {})
    backsolve(secondary,sorted(secondary,reverse=True),values)
    backsolve({i:(r,F()) for i,(r,_) in inner.items()},reversed(internal),values)
    exterior_order=sorted(outer,key=lambda i:(frequency[i],i),reverse=True)
    backsolve({i:(r,F()) for i,(r,_) in outer.items()},exterior_order,values)
    return values


def sparse_proposal(fixed,inner,active,radii,identity,native,exterior_limits):
    ids=sorted(active)
    eq=[r for r,_ in inner.values()]+[r for r,_ in fixed]
    rhs=[0.]*len(inner)+[float(v) for _,v in fixed]
    matrix=sparse_matrix(eq,ids)
    matrix=hstack((matrix,-matrix),format="csr")
    for i in ids:
        if i not in radii and i not in exterior_limits:
            exterior_limits[i]=RADIUS**len(selected_steps(native(i)))
    for ceiling in (F(1,4),F(1,2),F(3,4)):
        bounds=[]
        for i in ids:
            limit=radii[i] if i in radii else exterior_limits[i]
            cap=F(1) if i==identity else min(ceiling,limit*F(15,16))
            bounds.append((0.,float(cap)))
        result=linprog(np.ones(2*len(ids)),A_eq=matrix,b_eq=rhs,bounds=bounds+bounds,method="highs")
        if result.success:
            x=result.x[:len(ids)]-result.x[len(ids):]
            scale=2**36
            return {i:F(round(float(v)*scale),scale) for i,v in zip(ids,x) if abs(v)>1e-12}
    raise ArithmeticError(result.message)


def audit(raw,cuts,mirrors,radii,w,values,goal,native,exterior_limits):
    raw_bad=[j for j,r in enumerate(raw) if dot(r,values)]
    mirror_bad=[j for j,r in mirrors if dot(r,values)]
    moment_bad=[(ch,k) for ch in w for k,r in w[ch].items() if dot(r,values)!=goal[ch,k]]
    violations=[(label,h-dot(r,values)) for label,r,h in cuts if dot(r,values)<h]
    box_bad=[]
    for j,v in values.items():
        if j in radii:
            cap=radii[j]
        else:
            if j not in exterior_limits:
                exterior_limits[j]=RADIUS**len(selected_steps(native(j)))
            cap=exterior_limits[j]
        if abs(v)>cap:
            box_bad.append((j,abs(v)-cap))
    return raw_bad,mirror_bad,moment_bad,violations,box_bad


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    parser.add_argument("--translated",action="store_true")
    args=parser.parse_args()
    raw,cuts,mirrors,radii,w,path_ids,identity,native,count=load_model()
    certificate_name=TRANSLATED if args.translated else OUTPUT
    summary_name="twin_native_translated.json" if args.translated else "twin_native.json"
    translated=None
    if args.translated:
        translated=translated_geometry(native,count)
        path_ids.update(translated["distinct_available_Gram_words"])
        previous=read_gzip(OUTPUT)
        refuted=[]
        for old in previous["cases"]:
            old_values=unpack(old["nonzero_native_words"])
            p=old_values[translated["one_point_id"]]
            old_diagonal=[None if row[d] is None else str(old_values.get(row[d],0)-p*p)
                          for d,row in enumerate(translated["right_Gram_ids"])]
            assert F(old_diagonal[2])==F(-1,64)
            refuted.append(old_diagonal)
        translated["old_diagonal_minus_one_point_squared"]=refuted
    twins=moment_twins()
    limits={}
    if args.verify:
        result=read_gzip(certificate_name)
        assert result["physical_rows"]==len(cuts) and result["original_equations"]==len(raw)
        assert result.get("translated_right_test")==translated
    else:
        active=set(radii)|path_ids
        direct={j for j,r in enumerate(raw) if r.keys()<=active}
        outer,inner,_,freq=echelon(raw,active,direct)
        assert len(inner)>=3919
        result={"periods":PERIODS,"beta":str(BETA),"physical_rows":len(cuts),"original_equations":len(raw),
                "all_available_native_words":count,"active_words":len(radii),"construction_active_words":len(active),
                "native_projection_rank":len(inner),"cases":[],"translated_right_test":translated}
    for j,case in enumerate(twins["thermal_measures"]):
        moments=full_moments(case)
        goal={(ch,k):AMPLITUDE*(2 if ch=="M" else 1)*v for ch in w for k,v in moments.items()}
        if args.verify:
            record=result["cases"][j]
            assert record["atoms"]==case["atoms"] and record["weights"]==case["weights"]
            values=unpack(record["nonzero_native_words"])
        else:
            pinned=[({i:F(1)},F(1) if i==identity else F(1,8)) for i in sorted(path_ids)]
            fixed=pinned+[(row,goal[ch,k]) for ch in ("E","M") for k,row in sorted(w[ch].items())]
            for attempt in range(5):
                proposal=sparse_proposal(fixed,inner,active,radii,identity,native,limits)
                values=particular(fixed,inner,outer,freq,proposal)
                failures=audit(raw,cuts,mirrors,radii,w,values,goal,native,limits)
                print("bounded lift",j,attempt,len(active),len(values),list(map(len,failures)),flush=True)
                if not any(failures):
                    break
                assert not any(failures[:4]), [(k,float(e)) for k,e in failures[3][:10]]
                bad_ids={k for k,v in failures[4]}
                assert not bad_ids<=active
                active.update(k for row in raw if bad_ids.intersection(row) for k in row)
                direct={i for i,row in enumerate(raw) if row.keys()<=active}
                outer,inner,_,freq=echelon(raw,active,direct)
        bad=audit(raw,cuts,mirrors,radii,w,values,goal,native,limits)
        print("twin",j,"nonzero",len(values),"failures raw,mirrors,moments,cuts,boxes",
              list(map(len,bad)), "first cuts",[(k,float(v)) for k,v in bad[3][:8]],"top boxes",[(k,float(v)) for k,v in sorted(bad[4],key=lambda i:-i[1])[:8]],flush=True)
        assert not any(bad)
        assert all(values[i]==(1 if i==identity else F(1,8)) for i in path_ids)
        if args.translated:
            p=values[translated["one_point_id"]]
            assert p==F(1,8)
            assert all(values[key]-p*p==F(7,64) for key in translated["distinct_available_Gram_words"])
        assert (moments[5]<SEPARATOR)==(j==0)
        if not args.verify:
            result["cases"].append({"atoms":case["atoms"],"weights":case["weights"],"W1_E":str(AMPLITUDE),
                "W5_over_W1_E":str(moments[5]),"W4_over_W1_E":str(moments[4]),
                "W5_minus_W1_over_96":str(AMPLITUDE*(moments[5]-SEPARATOR)),
                "all_E_W":{k:str(goal["E",k]) for k in range(1,11)},
                "all_M_W":{k:str(goal["M",k]) for k in range(1,11)},"nonzero_native_words":pairs(values)})
    goals={"upper_W5_over_W1":{"normalized_W5":1},"upper_minus_W5_over_W1":{"normalized_W5":-1}}
    readout={"normalized_W5":combination([(1/AMPLITUDE,w["E"][5])])}
    mirrors=mirrors+[("calibration_W2",combination([(1,w["E"][2]),(-F(1,40),w["E"][1])])),
                     ("calibration_W3",combination([(1,w["E"][3]),(-F(1,72),w["E"][1])]))]
    cuts=cuts+[("amplitude_lower",w["E"][1],AMPLITUDE),
               ("amplitude_upper",combination([(-1,w["E"][1])]),-AMPLITUDE)]
    if args.verify:
        duals=result["support_duals"]
    else:
        joint=read_gzip("shared_joint_certificate.json.gz")
        projected=[(unpack(q["row"]),unpack(q["from_raw"]),q["direct"]) for q in joint["joint_projection"]]
        duals={}
        for objective_name,parts in goals.items():
            t=combination([(F(c),readout[k]) for k,c in parts.items()])
            duals[objective_name]=dual_run(t,radii,raw,projected,mirrors,cuts,2**29)
        result["support_duals"]=duals
    check_duals(duals,goals,readout,radii,raw,mirrors,cuts)
    interval=(-F(duals["upper_minus_W5_over_W1"]["upper_exact"]),F(duals["upper_W5_over_W1"]["upper_exact"]))
    assert interval[0]<=F(result["cases"][0]["W5_over_W1_E"])<SEPARATOR<F(result["cases"][1]["W5_over_W1_E"])<=interval[1]
    print("certified W5/W1 outer support",float(interval[0]),float(interval[1]),flush=True)
    if not args.verify:
        common={"periods":PERIODS,"beta":str(BETA),"physical_rows":result["physical_rows"],
                "original_equations":result["original_equations"],"native_words":result["all_available_native_words"],
                "active_words":result["active_words"],"calibration":{"W1_E":str(AMPLITUDE),"W2_over_W1":"1/40","W3_over_W1":"1/72"},
                "translated_right_test":translated,
                "M_W_over_E_W":"2","plaquette_temporal_spatial_D":"1/8","separator_W5_over_W1":str(SEPARATOR),
                "outer_ratio_interval_exact":[str(v) for v in interval],"inner_convex_ratio_interval":
                   [rec["W5_over_W1_E"] for rec in result["cases"]],
                "normalized_W5_separation_exact":twins["fifth_lag_separation"],
                "cases":[{k:v for k,v in rec.items() if k!="nonzero_native_words"}|
                         {"nonzero_word_count":len(rec["nonzero_native_words"])} for rec in result["cases"]]}
        (HERE/summary_name).write_text(json.dumps(common,indent=2)+"\n")
        (HERE/certificate_name).write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
    print("verified two native extensions",flush=True)


if __name__=="__main__":
    main()
