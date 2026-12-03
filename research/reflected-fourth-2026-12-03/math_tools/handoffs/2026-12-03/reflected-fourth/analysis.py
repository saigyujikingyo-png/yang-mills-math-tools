"""Paired, chain-level descriptive replay. No redefinition of a prior acceptance event."""
from fractions import Fraction
import json
import numpy as np
from measure import HERE,OLD,read,ref,digest
import cyclic,orbit,refresh


def stat(r):
    r=np.asarray(r)
    return {"mean":float(r.mean()),"chain_se":float(r.std(ddof=1)/np.sqrt(len(r))),
            "cold":float(r[::2].mean()),"hot":float(r[1::2].mean())}


def short():
    z=cyclic.read().mean(axis=1)
    diagonal=z.trace(axis1=2,axis2=3)/3
    u=z.mean(axis=(2,3))
    gain=u[:,2:]@np.array([9/8,3/2,1/2])
    wrong=diagonal[:,2:]@np.array([9/8,3/2,1/2])
    ledger=json.loads((OLD/"analysis.json").read_text())
    w=np.array(list(map(lambda s:float(Fraction(s)),ledger["weights"]["total"])))
    rows=cyclic.old_frames()[:,:,1].mean(axis=1)@w
    assert abs(rows.mean()-ledger["rows"]["total"]["mean"])<1e-14
    y=u.mean(0)
    return dict(original_frozen=ledger["rows"]["total"],original_paired=stat(rows),
                spectral_tangent_plugin=float(y[0]*(y[1]/y[0])**2*(1.5+y[1]/y[0])**2/2),
                original_plus_new_raw_gain=stat(rows+gain),gain=stat(gain),
                diagonal_only_invalid=stat(wrong),paired_difference=stat(gain-wrong),
                all_Abar=[stat(v) for v in u.T],raw_matrices=z.mean(0).tolist(),
                raw_matrix_se=(z.std(axis=0,ddof=1)/np.sqrt(len(z))).tolist())


def long():
    a=read().mean(axis=2)
    old=ref().mean(axis=2)
    extra=orbit.read().mean(axis=2)
    recheck=refresh.load().mean(axis=2)
    archive=json.loads((OLD/"bridge-analysis.json").read_text())
    out={}
    for i,L in enumerate(("4","6")):
        x=a[i];N=old[i,:,1,15]
        orig=archive["boxes"][L]
        assert abs(N.mean()-orig["norm"]["mean"])<1e-15
        G=x[:,16:25].reshape(len(N),3,3)
        a2=recheck[i]
        diag={"matched_centers_raw":stat(a2[:,0]),"new_inner_seed":stat(a2[:,33]),
            "new_inner_alt":stat(a2[:,34]),"first_minus_ref":stat(x[:,55]-N),
            "first_minus_raw":stat(x[:,55]-x[:,15]),"second_minus_ref":stat(a2[:,33]-N),
            "second_minus_raw":stat(a2[:,33]-x[:,15]),"second_minus_first":stat(a2[:,33]-x[:,55]),
            "second_minus_matched_start":stat(a2[:,33]-a2[:,0]),
            "sweep_diagonal_positive_zero_negative_zero":[stat(y) for y in a2[:,:33].T]}
        r=dict(old_intervals=orig["interval"],original_W=stat(N),raw_W=stat(x[:,15]),
               raw_reflected_gram=G.mean(0).tolist(),raw_gram_se=(G.std(0,ddof=1)/np.sqrt(len(N))).tolist(),
               raw_alternating=stat(G.mean((1,2))),Abar=[stat(c) for c in x[:,25:30].T],
               W_minus_four_Abar1=stat(N-4*x[:,26]),
               filtered_W=stat(x[:,55]),filtered_alternating=stat(x[:,56]),lag8=stat(x[:,57]),
               lag8_alternating=stat(x[:,58]),same_outer_check=diag,words={},filters={})
        for j,label in enumerate(("M","R","R-U","U","M+R")):
            q=x[:,30+5*j:35+5*j]
            g,l,h,p,y=q.mean(0)
            r["words"][label]=dict(columns=[stat(u) for u in q.T],H0_plugin=h/g**2,K_plugin=p/g**2,
                row_optimized_in_sample=float((y**2/(np.sqrt((1+(.41986 if i==0 else .162313))*p)-l))-N.mean()/2))
        for k,n in enumerate(("raw_sq","mean_sq","off2","off4","blocks","lag10")):
            f={"one_end":stat(x[:,59+15*k])}
            for m,label in enumerate(("equal","delayed")):
                B=extra[i,:,k,m]
                v=B.mean(axis=(1,2))
                j=60+15*k+7*m
                parts=x[:,j:j+7]
                cap=[(49.36,5.63),(108.71,11.13)][i][m]
                test=cap*(2.e-4*N-1.e-8)-(1+.43**36)*v
                diag=B.trace(axis1=1,axis2=2)/3
                assert np.max(abs(diag-parts[:,-1]))<1.e-12
                f[label]=dict(single_direction=stat(diag),averaged_squares=stat(v),gap=stat(diag-v),
                             paired_tangent=stat(test),K_required=cap,parts=[stat(a) for a in parts.T],
                             matrix=B.mean(0).tolist(),matrix_se=(B.std(0,ddof=1)/np.sqrt(len(N))).tolist())
            r["filters"][n]=f
        out[L]=r
    return out


def report():
    return {"digests":{s:digest(HERE/s) for s in ("cyclic.npz","moments.npz","orbit.npz","refresh.npz")},
            "h_equals_a":short(),"h_equals_4a":long()}


if __name__=="__main__":print(json.dumps(report(),indent=2,allow_nan=False))
