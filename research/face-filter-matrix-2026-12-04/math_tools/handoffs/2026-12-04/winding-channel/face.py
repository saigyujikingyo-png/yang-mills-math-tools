"""Rebuild the two-box local plane estimate from frozen temporal groups and site frames."""
import json
from fractions import Fraction
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t

DAY = Path(__file__).resolve().parent.parent
TIME = DAY / "time42/inputs.json"
SITES = DAY / "local-plane-score/site-frames.npz"


def trace_tail(side, steps):
    period, ratio, remainder = (8, .420, .898) if side == 4 else (6, .256, .797)
    return ratio ** (steps//period) * remainder ** (steps % period)


def endpoint(values, side_sign, multiplier, pad):
    return values.mean() + side_sign * (multiplier * values.std(ddof=1)/sqrt(len(values)) + pad)


def rebuild(side, groups, frames):
    obs = np.array([[float(Fraction(s)) for s in row] for row in groups])
    assert obs.shape == (24, 10) and frames.shape == (16, 12, 29)
    delta = 1e-9 + 24 * side**3 * (trace_tail(side, 283) + trace_tail(side, 288))
    w1_lower = endpoint(obs[:,7], -1, 6, delta)
    w2_upper = endpoint(obs[:,8], 1, 6, delta)
    w0_upper = endpoint(obs[:,0]+obs[:,8], 1, 6, 3*delta)

    # Columns 5..28 hold four paired exterior cuts, each with three
    # same-site and three separately plane-averaged conditional products.
    cuts = frames[:,:,5:].reshape(16, 12, 4, 6)
    plane = cuts[:,:,:,3].mean(axis=(1,2))
    size = 1
    bridge_pad = size*(sqrt((1+trace_tail(side,56))*trace_tail(side,520))+trace_tail(side,288))
    predictors = endpoint(plane, 1, t.isf(.01/(2*18),15), bridge_pad+4e-11)
    assert predictors > 0
    contact = w1_lower/(2*side**1.5)
    cost = w0_upper/(4*side**2)
    net = contact-sqrt(w2_upper*predictors)
    share = max(net, 0)**2/(w2_upper*cost)

    # The source-star comparison uses all signed entries on the same chain.
    # Column 1 is W1-W3. The padding pays the original primitive errors.
    weak = ((1+1/256)*obs[:,7]-(11/64)*obs[:,8]-obs[:,1])/(2*side**1.5)
    weak_pad = (1+1/256+11/64+2)*delta/(2*side**1.5)
    return dict(w1_lower=w1_lower, w2_upper=w2_upper, w0_upper=w0_upper, predicted_square_upper=predictors,
                contact_lower=contact, plane_square_upper=cost, net_lower=net, share_lower=share,
                weak_signed=[endpoint(weak, sign, 6, weak_pad) for sign in (-1,1)])


def check():
    from hashlib import sha256
    assert sha256(TIME.read_bytes()).hexdigest() == TIME_DIGEST
    assert sha256(SITES.read_bytes()).hexdigest() == SITES_DIGEST
    groups=json.loads(TIME.read_text())["groups"]
    with np.load(SITES,allow_pickle=False) as data:
        result={side:rebuild(side,groups[str(side)],data["L"+str(side)]) for side in (4,6)}
    for side,lower in ((4,.0149123),(6,.0127267)):
        row=result[side]
        assert row["share_lower"]>lower
        assert row["weak_signed"][0]<0<row["weak_signed"][1]
        print("local propagated PM", side, json.dumps(row, sort_keys=True))
    # Two purity tails, the old site's 18 simultaneous intervals, six new
    # one-sided temporal endpoints, optionally two new two-sided weak rows.
    print("two-box union work budgets", .04+6*t.sf(6,23), .04+10*t.sf(6,23))


TIME_DIGEST = "cf940efe6e802e8fb498221e7a4b84b346b43cd988c5d521ad55701a46b62d3d"
SITES_DIGEST = "c0a28ccf119f3e3f1529e85497c5a83fd152d700615455847a00b444f741ada2"


if __name__ == "__main__":
    check()

