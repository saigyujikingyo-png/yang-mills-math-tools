"""Same-frame cost estimates and deterministic algebra checks, no claims of coverage."""
from pathlib import Path
import numpy as np
import json
from replay import BASE,BUNDLE

TRI = np.triu_indices(3)


def matrix(x):
    t = np.zeros((3,3))
    t[TRI] = x
    return t+np.triu(t,1).T


def eig(a,b):
    q=np.linalg.inv(np.linalg.cholesky(b))
    return np.linalg.eigvalsh(q@a@q.T)


def report(x, J):
    G,H,delta,pair,A,B,C,D,N,K=map(matrix,x)
    assert np.min(np.linalg.eigvalsh(G))>0
    # G = G_local. delta = mean of parity-projection savings.
    # A and B are the two four-position within-orbit variances.
    gains = dict(one_parity=delta, mix=delta+pair, raw_orbit=A,
                 mix_two=delta+pair+D, mix_four=delta+pair+B)
    # Control (1-t)I+t(P_even+P_odd)/2 followed by the entire orbit.
    # E|S-T S|² = delta - pair = N; also measure N directly as a check.
    lin = delta - A + C
    qua = delta - pair - A - B + 2*C
    check_1 = eig(N-delta+pair,G)
    check_2 = eig(K-(N-A-B+2*C),G)
    # N is recorded at the original field. It agrees with its orbit average
    # in expectation only. Use this difference for a stationarity diagnostic.
    assert np.min(np.linalg.eigvalsh(qua))>0
    for q in (1,1.5,2):
        gains[f"extrapolate_{q}"]=A+2*q*lin-q*q*qua
    assert np.allclose(gains['extrapolate_1'],gains["mix_four"],rtol=0,atol=1.e-12)
    qbest = np.diag(lin)/np.diag(qua)
    best = np.diag(A)+np.diag(lin)**2/np.diag(qua)
    def fit(M):
        return float(J@np.linalg.solve(M,J))
    before=fit(G)
    shift=np.eye(7,k=1)+np.eye(7,k=-1)
    prod=np.kron(np.eye(7),G)+np.kron(shift,H)
    rhs=np.r_[np.zeros(9),J,np.zeros(9)]
    raw_seven=float(rhs@np.linalg.solve(prod,rhs))
    after={k:fit(G-v)/before for k,v in gains.items()}
    out={"eig":{k:eig(v,G).tolist() for k,v in gains.items()},
         "per_field":{k:(np.diag(v)/np.diag(G)).tolist() for k,v in gains.items()},
         "extra_after_mix":eig(B,G).tolist(),
         "extra_after_mix_relative":eig(B,G-delta-pair).tolist(),
         "two_to_four":eig(B-D,G).tolist(),
         "same_control_direct_minus_identity":check_1.tolist(),
         "orbit_minus_start":check_2.tolist(),
         "extrapolation_over_mix":eig(gains["extrapolate_1.5"]-gains["mix_four"],G).tolist(),
         "direct_extrapolation":eig(A+3*lin-2.25*K,G).tolist(),
         "optimal_per_word_t":qbest.tolist(),
         "fit_gain_per_word":(best/np.diag(G)).tolist(),
         "pilot_J":J.tolist(),"pilot_central":before,
         "pilot_seven_vs_central":raw_seven/before,
         "pilot_vs_central":after,
         "mix_four_over_two_readings":eig(gains["mix_four"]-gains["mix_two"],G).tolist(),
         "H":eig(H,G).tolist()}
    return out


def analyze():
    with np.load(BASE,allow_pickle=False) as z:
        old=z["frames"]
    with np.load(BUNDLE,allow_pickle=False) as z:
        new=z["frames"]
    with np.load(BASE.parent.parent/"joint-field"/"bridge-pilot.npz",allow_pickle=False) as z:
        joint=z["frames"]
    assert np.array_equal(joint[:,:,:,1,3:15],old[:,:,:,:12])
    assert old.shape == new.shape == (2,12,48,42)
    assert np.isfinite(new).all()
    out={}
    for i,L in enumerate((4,6)):
        y=np.concatenate([old[i].reshape(12,48,7,6)[:,:,[2,4,5]],
                          new[i].reshape(12,48,7,6)],axis=2).mean(axis=1)
        J=joint[i,:,:,1,:3].mean(axis=1)
        full=report(y.mean(axis=0),J.mean(axis=0))
        loo=[report(np.delete(y,j,axis=0).mean(axis=0),np.delete(J,j,axis=0).mean(axis=0)) for j in range(12)]
        full["delete_one"]={}
        for field in ("extra_after_mix","extra_after_mix_relative","two_to_four","same_control_direct_minus_identity","extrapolation_over_mix","direct_extrapolation"):
            a=np.array([q[field] for q in loo])
            full["delete_one"][field]=[a.min(axis=0).tolist(),a.max(axis=0).tolist()]
        for field in full["eig"]:
            a=np.array([q["eig"][field] for q in loo])
            full["delete_one"][field]=[a.min(axis=0).tolist(),a.max(axis=0).tolist()]
        fitted=[q["pilot_vs_central"]["extrapolate_1.5"] for q in loo]
        full["delete_one"]["pilot_gain"]=[min(fitted),max(fitted)]
        # Use outer chains as the units for descriptive consistency checks.
        r=y[:,8]-y[:,2]+y[:,3]
        full["direct_control_difference_SE"]=(r.mean(axis=0)*np.sqrt(12)/r.std(axis=0,ddof=1)).tolist()
        r=y[:,9]-y[:,8]+y[:,4]+y[:,5]-2*y[:,6]
        full["orbit_start_difference_SE"]=(r.mean(axis=0)*np.sqrt(12)/r.std(axis=0,ddof=1)).tolist()
        full["row_means"]=y.mean(axis=0).tolist()
        full["row_SE"]=(y.std(axis=0,ddof=1)/np.sqrt(12)).tolist()
        out[str(L)]=full
    return out


if __name__=="__main__":
    print(json.dumps(analyze(),indent=2))
