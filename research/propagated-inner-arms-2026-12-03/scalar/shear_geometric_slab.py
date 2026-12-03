"""Rational weak-field certificate and a separate, retrospective chain check."""
import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


def certificate(units, legs, h, length, desired):
    pi = Q(22, 7)
    s, k, length = Q(units, 10**8), Q(h, 10**6), Q(length)
    assert k*k > 4*s*(1+s/24**2)
    x = legs*(pi*pi*k+8*s/24)
    assert 0 < x < 1
    ratio = 1+x+x*x/(2*(1-x/3))
    assert 12*ratio*legs < length**2
    noise = pi*pi*k+16*s/24
    assert noise < Q(1, 50) and 48**2/(1-noise) < 49**2
    error = Q(12, 100000)
    assert (24*53*s/6)**2 * ratio < error**2
    cost = ratio*(288+32*s)
    assert cost < 18**2
    cost += 36*error+error**2
    response = 12*(1-ratio*(1-Q(15, 16)**4))-2*pi*k*length
    assert response > 0 and response**2 > Q(desired)*cost
    return dict(sigma_upper=str(s), support_at_most=legs,
                curvature_upper=str(k), cost_upper=str(cost), response_lower=str(response),
                fraction_lower=desired)


def test_profile():
    # Exact finite quadratic form completion, including nonmonotone paths.
    count = 0
    for r in [Q(1, 4), Q(1, 2), Q(9, 10), Q(99, 100)]:
        beta = Q(24)
        mag = beta*(1-r)**2/(4*r)
        k = beta*(1-r)+2*mag
        assert k*k == 4*mag*(beta+mag)
        for mid in product((Q(-1), Q(0), Q(1, 2), Q(1)), repeat=4):
            seq = (Q(1), *mid, Q(0))
            c = sum(beta*(u-v)**2+2*mag*(u*u+v*v) for u, v in zip(seq, seq[1:]))
            remainder = sum(beta/r*(v-r*u)**2 for u, v in zip(seq, seq[1:]))
            assert c == k+remainder
            count += 1
    return count


def audit():
    import numpy as np
    base = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03"
    folder = base/"transported-slab-control"
    with np.load(base/"gradient-probe/pilot-parity.npz", allow_pickle=False) as data:
        old = data["frames"].reshape(2, 12, 48, 7, 6)
    with np.load(folder/"transport.npz", allow_pickle=False) as data:
        new = data["frames"].reshape(2, 12, 48, 7, 6)
    ref = json.loads((folder/"report.json").read_text())["scalar"]
    out = {}
    for i, side in enumerate(("4", "6")):
        pair, a, b, c, _, n, k = new[i].transpose(2, 0, 1, 3)
        delta = old[i, :, :, 5, :]
        v = np.concatenate((n-delta+pair, k-n+a+b-2*c), axis=2).mean(axis=1)
        def stat(x):
            return x.mean(axis=0)*np.sqrt(len(x))/x.std(axis=0, ddof=1)
        score = stat(v)
        original = ref[side]["direct_control_difference_SE"]+ref[side]["orbit_start_difference_SE"]
        assert max(abs(score-original)) < 1e-9
        j = int(abs(score).argmax())
        leave = [stat(np.delete(v, ix, axis=0))[j] for ix in range(12)]
        # Keep each chain's 12 entries together. This is a diagnostic only.
        flips = np.asarray(list(product((-1, 1), repeat=12)))
        sums = flips@v
        ratios = np.abs(sums)/np.sqrt((v*v).sum(axis=0))
        cutoff = ratios[-1].max()
        count = int((ratios.max(axis=1) >= cutoff-1e-12).sum())
        out[side] = dict(which="direct" if j < 6 else "orbit",
                         zero_based_pair=list(map(int, np.array(np.triu_indices(3))[:, j % 6])),
                         signed_chain_SE=round(float(score[j]), 8),
                         delete_one_same_entry=[round(float(x), 8) for x in (min(leave), max(leave))],
                         positive_chains=int((v[:, j] > 0).sum()),
                         sign_flip_max12_at_least_observed=count, flips=len(flips))
    return out


if __name__ == "__main__":
    print(json.dumps(dict(profiles=test_profile(), training_only=audit(),
                          weak=[certificate(1, 8, 201, "10.4", ".29006"),
                                certificate(36, 8, 1201, "10.4", ".25122"),
                                certificate(48, 7, 1386, "9.7", ".25049")]), indent=2))
