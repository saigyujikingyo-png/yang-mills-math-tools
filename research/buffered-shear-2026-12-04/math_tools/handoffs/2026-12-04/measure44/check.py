"""Recompute every fixed working interval from binary64 frames and preserve whole-chain pairing."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

import upstream


HERE=Path(__file__).resolve().parent
DESIGN=json.loads((HERE/"design.json").read_text())
ALPHA=DESIGN["testing"]
C=np.array([1/256,-11/64,1.])
N,L=288,4
WORD_INF={"wind":3*L,"cube":4*L}
RAW_COEFF={"wind":1.5,"cube":3.}
M_INF=2*L**1.5
FP_PAD=1.e-9
DEN_C=np.array([C[i]*C[j]*(1 if i==j else 2) for i in range(3) for j in range(i,3)])
PRIMARY_FRAME_HASH="7a676e92b20e4db7967d22f325eb634fd996e51818dc93f3d7388c1d3efa349b"
CONFIRM_FRAME_HASH="e316bacf65640630d1d5bfa15f47dcf43dc4d95f68772fda79fc7b336ae6af19"


def heat(n):
    return float(F(".420")**(n//8)*F(".898")**(n%8))


def trace(a,b,j):
    # Drop the favorable thermal normalizer, once for each raw insertion pair.
    return a*b*(heat(N-j)+heat(N))


def coeff(layout,shift):
    row=np.zeros(8)
    row[np.arange(1,4)*layout+shift-1]=C
    return row


def stats(data,alpha,thermal_pad=0.,numeric_pad=0.,thermal_Z=False):
    means=data.mean(axis=1)
    m,se=means.mean(),means.std(ddof=1)/np.sqrt(len(means))
    mult=t.ppf(1-alpha/2,len(means)-1)
    radius=se*mult
    cold=means[::2]; hot=means[1::2]
    # Read the first and last half of every outer chain as a paired diagnostic.
    half=data.shape[1]//2
    shift=data[:,half:].mean(1)-data[:,:half].mean(1)
    record=dict(mean=m,se=se,df=len(means)-1,tail=alpha,t_multiplier=mult,
                circle_interval=[m-radius-numeric_pad,m+radius+numeric_pad],
                heat_pad=thermal_pad,numeric_pad=numeric_pad,
                cold_mean=cold.mean(),hot_mean=hot.mean(),
                hot_minus_cold=hot.mean()-cold.mean(),
                hot_minus_cold_se=np.sqrt(hot.var(ddof=1)/len(hot)+cold.var(ddof=1)/len(cold)),
                second_minus_first_half=shift.mean(),half_shift_se=shift.std(ddof=1)/np.sqrt(len(means)))
    if thermal_Z:
        # This only gives the upper endpoint for the vacuum source norm.
        record["vacuum_upper"]=max(0,(1+heat(N))*record["circle_interval"][1])
    else:
        record["vacuum_interval"]=[record["circle_interval"][0]-thermal_pad,
                                   record["circle_interval"][1]+thermal_pad]
    return record


def signed(frames,wi,row,alpha,direct=False):
    word=("wind","cube")[wi]
    data=frames[:,:,48+wi] if direct else frames[:,:,wi*8:wi*8+8]@row
    heat_cost=sum(abs(a)*trace(WORD_INF[word],M_INF,j) for j,a in enumerate(row,1))
    result=stats(data,alpha,heat_cost,FP_PAD*RAW_COEFF[word]*np.abs(row).sum())
    result["lag_coefficients"]=row.tolist()
    chain=frames[:,:,8*wi:8*wi+8].mean(1)
    covariance=np.cov(chain.T)/len(chain)
    result["sum_of_signed_means"]=(chain.mean(0)*row).tolist()
    result["variance_same_chain"]=float(row@covariance@row)
    result["variance_ignoring_cross_terms"]=float((row**2)@np.diag(covariance))
    for start,method in ((16,"single_integrated"),(32,"raw")):
        other=(frames[:,:,start+wi*8:start+wi*8+8]@row).mean(1)
        result[method+"_se"]=other.std(ddof=1)/np.sqrt(len(other))
        paired=other-data.mean(1)
        result[method+"_minus_full_mean"]=paired.mean()
        result[method+"_minus_full_se"]=paired.std(ddof=1)/np.sqrt(len(paired))
    np.testing.assert_allclose(result["se"]**2,result["variance_same_chain"],rtol=2e-11,atol=1e-26)
    return result


def load_cohort(prefix):
    cfg=json.loads((HERE/(prefix+"design.json")).read_text())["sampling"]
    with np.load(HERE/(prefix+"frames.npz"),allow_pickle=False) as z:
        f=z["frames"]
    assert f.shape==(cfg["chains"],cfg["frames"],100) and np.isfinite(f).all()
    assert np.all(f[:,:,99]==cfg["inner_readings"])
    assert np.all((0<f[:,:,61])&(f[:,:,61]<1))
    sha=sha256(f.tobytes()).hexdigest()
    assert sha==(CONFIRM_FRAME_HASH if prefix else PRIMARY_FRAME_HASH)
    raw=f[:,:,64:96].reshape(*f.shape[:2],4,8)
    np.testing.assert_allclose(raw[:,:,0]-raw[:,:,1]/2,f[:,:,:8],rtol=0,atol=7.e-16)
    np.testing.assert_allclose(raw[:,:,2]-2*raw[:,:,3],f[:,:,8:16],rtol=0,atol=9.e-16)
    loss=coeff(1,0)-coeff(1,2)
    np.testing.assert_allclose(f[:,:,:16].reshape(*f.shape[:2],2,8)@loss,f[:,:,48:50],atol=3.e-17,rtol=0)
    np.testing.assert_allclose(f[:,:,50:56]@DEN_C,f[:,:,56],atol=2.e-17,rtol=0)
    np.testing.assert_allclose(f[:,:,89]*np.sqrt(L),f[:,:,50],atol=2.e-17,rtol=0)
    assert np.all(f[:,:,62:64]==f[:,:,62:64].astype("uint64"))
    ids=(f[:,:,62].astype("uint64")<<np.uint64(32))|f[:,:,63].astype("uint64")
    assert len(np.unique(ids))==ids.size
    return f,sha,ids


def separate(interval):
    a,b=interval
    return max(a,-b,0.),max(abs(a),abs(b))


def variational(rows,cube_row):
    D=rows["source_cost"]["vacuum_upper"]
    out={}
    for word,r in (("wind",rows["wind_loss"]),("cube",cube_row)):
        lo,hi=separate(r["vacuum_interval"])
        jl,jh=rows[word+"_cost"]["vacuum_interval"]
        assert jl>0 and D>0
        lower,upper=lo*lo/jh,hi*hi/jl
        out[word]=dict(response_abs_bounds=[lo,hi],dirichlet_projection_bounds=[lower,upper],
                       loss_fraction_lower=lower/D,
                       full_two_endpoint_bridge_absolute_lower=lower/upstream.KERNEL_RATIO,
                       full_two_endpoint_bridge_fraction_lower=lower/D/upstream.KERNEL_RATIO)
    g=out["wind"]["dirichlet_projection_bounds"][0]
    k=out["cube"]["dirichlet_projection_bounds"][1]
    out["span_added_after_cube"]={"absolute_lower":max(0.,g-k),"fraction_lower":max(0.,g-k)/D,
                                  "cube_to_wind_projection_upper":k/g if g else None}
    # Plane averaging commutes with translation-invariant f and its time loss.
    radius=out["cube"]["response_abs_bounds"][0]
    out["single_cube"]={"response_interval":[x/L for x in cube_row["vacuum_interval"]],
                        "absolute_lower":(radius/L)**2/16,"fraction_lower":(radius/L)**2/(16*D)}
    wr=out["wind"]["response_abs_bounds"][0]
    out["fixed_winding_cut"]={"absolute_lower":wr**2/(3*L)**2,
                              "fraction_lower":wr**2/((3*L)**2*D)}
    return out


def sign_sensitivity(frames,result):
    means=frames[:,:,49].mean(1)
    n=len(means)
    m=means.mean()
    pad=result["heat_pad"]+result["numeric_pad"]
    # These alternative units/deletions diagnose the narrow registered endpoint.
    def interval(values):
        se=values.std(ddof=1)/np.sqrt(len(values))
        half=t.ppf(.99,len(values)-1)*se+pad
        return [values.mean()-half,values.mean()+half]
    dropped=[interval(np.delete(means,i))[1] for i in range(n)]
    return dict(se_factor_touching_zero=(-m-pad)/(result["t_multiplier"]*result["se"]),
                two_sided_tail_at_zero=2*t.sf((-m-pad)/result["se"],n-1),
                raw_numeric_pad_touching_zero=FP_PAD*(-m-result["t_multiplier"]*result["se"]-
                                                      result["heat_pad"])/result["numeric_pad"],
                adjacent_cold_hot_paired_interval=interval(means.reshape(-1,2).mean(1)),
                delete_one_upper_range=[min(dropped),max(dropped)],
                delete_one_upper_at_or_above_zero=sum(x>=0 for x in dropped),
                negative_chain_count=int(np.count_nonzero(means<0)))


def cold_hot_groups(first,confirm):
    first=(first[::2]+first[1::2])/2
    confirm=(confirm[::2]+confirm[1::2])/2
    loss=coeff(1,0)-coeff(1,2)
    rows={"wind_loss":signed(first,0,loss,.012,True)}
    for wi,word in enumerate(("wind","cube")):
        g=WORD_INF[word]
        rows[word+"_cost"]=stats(first[:,:,57+wi]-first[:,:,59+wi],.001,
                                 trace(g,g,0)+trace(g,g,2),2*FP_PAD*RAW_COEFF[word]**2)
    rows["source_cost"]=stats(first[:,:,56],.001,numeric_pad=FP_PAD*np.abs(DEN_C).sum(),thermal_Z=True)
    cube=signed(confirm,1,loss,.020,True)
    return {"wind_loss":rows["wind_loss"]["vacuum_interval"],
            "cube_loss":cube["vacuum_interval"],"source_cost_upper":rows["source_cost"]["vacuum_upper"],
            "comparison":variational(rows,cube)["span_added_after_cube"]}


def main_report():
    f,sha,ids=load_cohort("")
    confirm,confirm_hash,confirm_ids=load_cohort("confirm-")
    assert not np.intersect1d(ids,confirm_ids).size
    base=coeff(1,0)
    shift=coeff(1,2)
    loss=base-shift
    rows={}
    for wi,word in enumerate(("wind","cube")):
        p=RAW_COEFF[word]
        rows[word+"_loss"]=signed(f,wi,loss,ALPHA["alpha_"+word+"_loss"],True)
        rows[word+"_response"]=signed(f,wi,base,ALPHA["alpha_cube_response"] if wi else .001)
        rows[word+"_shift"]=signed(f,wi,shift,.001)
        rows[word+"_layout2_loss"]=signed(f,wi,coeff(2,0)-coeff(2,2),.001)
        rows[word+"_shift4_loss"]=signed(f,wi,base-coeff(1,4),.001)
        g=WORD_INF[word]
        rows[word+"_cost"]=stats(f[:,:,57+wi]-f[:,:,59+wi],.001,trace(g,g,0)+trace(g,g,2),2*FP_PAD*p*p)
        rows[word+"_cost0"]=stats(f[:,:,57+wi],.001,trace(g,g,0),FP_PAD*p*p)
    rows["source_cost"]=stats(f[:,:,56],.001,numeric_pad=FP_PAD*np.abs(DEN_C).sum(),thermal_Z=True)
    rows["source_cost"]["six_mean_contributions"]=(f[:,:,50:56].mean((0,1))*DEN_C).tolist()
    rows["source_W2"]=stats(f[:,:,50],.001,trace(M_INF,M_INF,2),FP_PAD)
    assert len(rows)==16
    assert set(rows)-{"wind_loss","cube_loss","cube_response"}==set(ALPHA["auxiliary"])
    assert sum(F(str(r["tail"])) for r in rows.values())==F(".035")
    confirm_cube=signed(confirm,1,loss,.020,True)
    confirm_result=variational(rows,confirm_cube)
    alternate_A=(213/256)**2*rows["source_W2"]["vacuum_interval"][1]
    A_lower=separate(rows["wind_response"]["vacuum_interval"])[0]**2/rows["wind_cost0"]["vacuum_interval"][1]
    def diagnostic(frames):
        # The archived 100-row arrays suffice to recover any other covariance.
        raw_indices=[*range(16),*range(48,62),*range(64,96)]
        means=frames[:,:,raw_indices].mean(1)
        return dict(frame_count=frames.shape[0]*frames.shape[1],mean_plaquette=frames[:,:,61].mean(),
                    primitive_indices=raw_indices,primitive_means=means.mean(0).tolist(),
                    covariance_of_full_chain_mean=(np.cov(means.T)/len(means)).tolist())
    return dict(frame_hashes=[sha,confirm_hash],shape=[list(f.shape),list(confirm.shape)],
                circle_length=N,heat_bounds={str(n):heat(n) for n in range(N-8,N+1)},
                heat_gauss_ratio=str(upstream.KERNEL_RATIO),
                maximum_single_cross_heat_pad={w:trace(g,M_INF,8) for w,g in WORD_INF.items()},
                full_distinct_parent_ids=len(np.unique(np.concatenate([ids.ravel(),confirm_ids.ravel()]))),
                original_rows=rows,independent_cube_confirmation=confirm_cube,
                confirmation_sign_sensitivity=sign_sensitivity(confirm,confirm_cube),
                adjacent_cold_hot_group_sensitivity=cold_hot_groups(f,confirm),
                first_cohort_projection_test=variational(rows,rows["cube_loss"]),
                confirmation_projection_test=confirm_result,
                source_normalization_check=dict(direct_unshifted_reader_A_lower=A_lower,
                    positive_W2_A_upper=alternate_A,
                    wind_fraction_with_W2_lower=confirm_result["wind"]["dirichlet_projection_bounds"][0]/alternate_A,
                    added_fraction_with_W2_lower=confirm_result["span_added_after_cube"]["absolute_lower"]/alternate_A),
                first_cohort_diagnostics=diagnostic(f),confirmation_diagnostics=diagnostic(confirm))


def canonical(value):
    if isinstance(value,dict):
        return {k:canonical(v) for k,v in value.items()}
    if isinstance(value,list):
        return [canonical(x) for x in value]
    if isinstance(value,(np.floating,float)):
        return float(f"{value:.12g}")
    if isinstance(value,np.integer):
        return int(value)
    return value


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write-report",action="store_true",help="replace report.json with the recomputed table")
    p.add_argument("--upstream",action="store_true",help="also recompute the raw short ladders and rational kernel bounds")
    args=p.parse_args()
    upstream.bridge_comparison_check()
    if args.upstream:
        print("sewn-ladder reconstruction",upstream.purity())
        print("Gauss kernel upper/lower ratio",upstream.kernel())
    report=canonical(main_report())
    destination=HERE/"report.json"
    if args.write_report:
        destination.write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n")
    else:
        reference=json.loads(destination.read_text())
        def verify(actual,saved,path=""):
            if isinstance(actual,dict):
                assert actual.keys()==saved.keys(),path
                for k,v in actual.items():verify(v,saved[k],path+"/"+k)
            elif isinstance(actual,list):
                assert len(actual)==len(saved),path
                for i,v in enumerate(actual):verify(v,saved[i],path+"/"+str(i))
            elif isinstance(actual,float):
                assert np.isclose(actual,saved,rtol=4.e-10,atol=2.e-23),path
            else:
                assert actual==saved,path
        verify(report,reference)
    print("new field IDs",report["full_distinct_parent_ids"],"raw binary64 hashes",*report["frame_hashes"])
    for name,r in (("winding loss",report["original_rows"]["wind_loss"]),
                   ("cube loss first",report["original_rows"]["cube_loss"]),
                   ("cube loss fresh",report["independent_cube_confirmation"])):
        print(name,"vacuum signed interval",r["vacuum_interval"])
    print(json.dumps(report["confirmation_projection_test"],indent=2))
