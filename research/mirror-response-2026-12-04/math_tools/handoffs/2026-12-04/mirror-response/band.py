"""Read the three true source cohorts and the signed old-wall response, by whole chain."""
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.stats import f as fisher, t as student

HERE = Path(__file__).resolve().parent
SIGNED = HERE.parent / "signed47"


def stats(x):
    chains = x.mean(axis=1)
    return chains.mean(), chains.std(ddof=1)/np.sqrt(len(chains))


def run():
    rho = .420
    heat = lambda n: rho**(n//8)*.898**(n%8)
    old = np.load(SIGNED / "legacy-h.npz", allow_pickle=False)["frames"]
    per_chain = old[..., 2:5].mean(axis=1)
    assert per_chain.shape == (32,3)
    mean = per_chain.mean(axis=0)
    cov = np.cov(per_chain.T)/len(per_chain)
    radius = np.sqrt(3*31/29*fisher.ppf(.99,3,29))
    error = np.array([1.5e-9+128*(heat(288-j)+heat(288)) for j in (1,2,3)])
    def lower(c):
        return c@mean-radius*np.sqrt(c@cov@c)-np.abs(c)@error

    source = np.load(SIGNED / "source-inputs.npz", allow_pickle=False)
    third = np.load(HERE.parent / "oriented-wilson" / "denominator-arms.npz", allow_pickle=False)["frames"]
    assert np.array_equal(third[..., -2:], source["replication"][..., :2])
    samples = (source["original"][...,5], source["confirm"][...,5], third[...,1])
    w_caps = []
    for values in samples:
        m, se = stats(values)
        w_caps.append((1+heat(288))*(m+student.ppf(1-.005/3,31)*se+1e-9))
    W2 = min(w_caps)
    raw_h = np.load(SIGNED / "frames.npz", allow_pickle=False)["cuts"][...,0]
    hm, hse = stats((raw_h**2).mean(axis=2))
    G = hm+student.ppf(.996,15)*hse+1e-9+2*64*heat(288)
    A = 5.516e-6
    endpoint = np.sqrt(A)*32*np.sqrt(heat(192))
    weak = np.array([1/256,-11/64,1])
    H = lower(weak)
    print("Hotelling radius, W2 upper endpoints, h-square upper:", radius, w_caps, G)
    print("same-source pairing lower, L2 endpoint allowance:", H, endpoint)
    assert W2 < .000266 and G < .722181
    for threshold in (Q(11,64), Q(9,50), Q(19,100), Q(1,5), Q(203,1000)):
        b = float(threshold)
        # d(x)=x^2-11x/64+1/256 reaches its minimum at 11/128.
        bound = max(Q(1,256), Q(57,16384), abs(threshold**2-Q(11,64)*threshold+Q(1,256)))
        signed_band = H-float(bound)*np.sqrt(W2*G)
        old_fraction = max(0, signed_band-endpoint)**2/(G*A)
        # q_b=x^2-bx+b^2/8. On x>b it is nonnegative and at most d(x).
        assert threshold >= Q(11,64) and (threshold-Q(11,64))*threshold+Q(1,256)-threshold**2/8 >= 0
        q = np.array([b*b/8, -b, 1])
        high = lower(q)-b*b/8*np.sqrt(W2*G)
        fraction = max(0, high)**2/(G*A)
        if threshold == Q(11,64):
            assert old_fraction > .00024
        if threshold == Q(1,5):
            assert high > 4e-6 and fraction > 4e-6
        print(f"b={threshold}: raw old signed={signed_band:.10g}, old fraction={old_fraction:.10g}, "
              f"band pairing via q_b={high:.10g}, band fraction={fraction:.10g}")


if __name__ == '__main__':
    run()
