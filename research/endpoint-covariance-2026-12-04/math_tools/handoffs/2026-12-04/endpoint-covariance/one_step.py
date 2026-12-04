"""Re-read the independent same-denominator cohorts and the one-step endpoint fork."""
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t

from observations import C, DATA, heat


HERE=Path(__file__).resolve().parent
FORK=HERE.parent/"strip45"
SEEDS_SHA="d1e6ee18a98f299f4271ec0b93c2d50f23d2485244d01c47338c45aa533dd185"


def chain_upper(x, risk, padding):
    return x.mean()+t.ppf(1-risk,len(x)-1)*x.std(ddof=1)/sqrt(len(x))+padding


def joint(a,b,fork,weight=.25):
    c=np.array(list(map(float,C)))
    n=len(a)
    assert len(b)==len(fork)==n
    costs=[a[:,56],b[:,56]]
    pad=1e-9*abs(c).sum()**2
    # The two ensembles have independent seeds and different chain variances.
    variances=np.array([np.var(x,ddof=1)/n for x in costs])
    w=np.array([weight,1-weight])
    mean=float(w@np.array([x.mean() for x in costs]))
    se=sqrt((w*w)@variances)
    def bound_A(risk):
        return (1+float(heat(288)))*(mean+t.ppf(1-risk,n-1)*se+pad)
    A=bound_A(.025)
    raw=b[:,:3]@c
    pad_r=sum(abs(v)*(192*float(heat(288-j)+heat(288))+1.5e-9) for j,v in enumerate(c,1))
    R=-chain_upper(-raw,.0005,pad_r)  # lower end of the two-sided .001 row
    H=chain_upper(fork[:,6],.004,1e-8+144*float(heat(286)+heat(288)))
    cut=chain_upper(fork[:,2],.002,1e-8+288*float(heat(288)))
    def result(source):
        delta=R-sqrt(source*H)
        return dict(common_upper=sqrt(source*H), residual_lower=delta, cut_share=max(0.,delta)**2/(source*cut),
                    after_old_plane=2*8.28e-64/3*max(0.,delta)**2/(source*cut))
    return dict(groups=n,weights=w.tolist(), A_means=[float(x.mean()) for x in costs],
                A_ses=np.sqrt(variances).tolist(),combined_mean=mean,combined_se=se,A_upper=A,
                A_upper_each=[(1+float(heat(288)))*chain_upper(x,.025,pad) for x in costs],
                two_sided_reflected_R_lower=R,fork_H_upper=H,single_cut_cost_upper=cut,
                norm_upper_at_which_test_turns=R*R/H,
                se_multiplier_at_which_test_turns=(R*R/H/(1+float(heat(288)))-pad-mean)/(t.ppf(.975,n-1)*se),
                left_tail_at_nonnegative_boundary=t.cdf((mean+pad)/se,n-1),
                conclusion=result(A),stricter_single_A_tail_at_0125=result(bound_A(.0125)))


def run():
    cohorts=[]
    identities=set()
    for f in (DATA/"frames.npz",DATA/"confirm-frames.npz",FORK/"frames.npz"):
        with np.load(f,allow_pickle=False) as src:
            frames=src["frames"]
        start=62
        if f.parent==FORK:
            assert frames.shape==(32,40,54) and sha256(frames.tobytes()).hexdigest()==SEEDS_SHA
            np.testing.assert_allclose(frames[:,:,2],frames[:,:,3]+frames[:,:,4],rtol=0,atol=8e-15)
            assert np.all((frames[:,:,10]+frames[:,:,11])/2+1e-15>=frames[:,:,6])
            start=0
        ids={tuple(map(int,row)) for row in frames[:,:,start:start+2].reshape(-1,2)}
        assert len(ids)==frames.shape[0]*frames.shape[1] and identities.isdisjoint(ids)
        identities.update(ids)
        cohorts.append(frames.mean(1))
    raw=joint(*cohorts)
    paired=joint(*(x.reshape(16,2,-1).mean(1) for x in cohorts))
    assert raw["conclusion"]["after_old_plane"]>7.60e-68
    assert paired["conclusion"]["after_old_plane"]>1.24e-68
    assert all(x>raw["norm_upper_at_which_test_turns"] for x in raw["A_upper_each"])
    assert raw["stricter_single_A_tail_at_0125"]["after_old_plane"]==0
    return dict(frames=len(identities), independent_chain_model=raw,paired_cold_hot=paired,
                equal_cohort_sensitivity=joint(*cohorts,weight=.5))
