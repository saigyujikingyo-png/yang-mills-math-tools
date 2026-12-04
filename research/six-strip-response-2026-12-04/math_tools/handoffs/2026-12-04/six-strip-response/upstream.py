"""Independently read the four-cube factors and six-cube historical Wilson ladders."""
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import exp, sqrt
import sys
from zipfile import ZipFile

import numpy as np
from scipy.stats import t as student

from analysis import C, HERE, OLD

FOUR = HERE.parent / "translated-strip.zip"
FOUR_HASH = "f3edc947f9dcd10d8bb60d258123b2e955524b982cf8c19db4012aebbd809535"


def four():
    assert sha256(FOUR.read_bytes()).hexdigest() == FOUR_HASH
    def h(n):
        return .420**(n//8)*.898**(n%8)
    def tail(x, risk, pad=0., upper=True):
        v = x.reshape(len(x), -1).mean(axis=1)
        width = student.isf(risk, len(v)-1)*v.std(ddof=1)/sqrt(len(v))+pad
        return float(v.mean() + (width if upper else -width))
    root = "math_tools/handoffs/2026-12-04/"
    with ZipFile(FOUR) as z:
        def read(name, key):
            with np.load(BytesIO(z.read(root+name)), allow_pickle=False) as npz:
                return npz[key]
        arms = read("denom48/frames.npz", "arms")[..., 0, :, :]
        left = np.roll(arms, 1, axis=2)
        grid = sum(C[i]*C[j]*left[..., 4-i, :]*arms[..., j, :]
                   for i in range(3) for j in range(3))
        measured = tail(grid, .025, 1e-9*sum(abs(C))**2)*(1+h(288))
        a = 2.752611e-7
        assert 2.7526102e-7 < measured < a
        contacts = []
        for label, risk, sup, floor in [("old_h", .005, 128, 91.4789e-6),
                                        ("original_contact", .0005, 192, 3.7199e-5)]:
            series = read("denom48/prior.npz", label)
            pad = sum(abs(c)*(1.5e-9+sup*(h(288-j)+h(288))) for j,c in enumerate(C,1))
            lower = tail(series@C, risk, pad, upper=False)
            assert lower >= floor
            contacts.append(floor)
        old_h, original_contact = contacts
        frames = read("translated-strip/frames.npz", "frames")
        g = frames[..., 2:27].reshape(24, 20, 5, 5)
        hcost = tail(g[..., 1,1], .0025, 1e-9+128*h(288))
        qcost = tail(g[..., 4,4], .0025, 1e-9+128*h(288))
        error = min(32*sqrt(a*h(192)), 16*(301/16)*8*h(192))
        old = max(0.,old_h-error)**2 / (a*hcost)
        forks = read("sewn-source-norm/residual.npz", "cuts")
        triple = forks[..., 4:].reshape(32, 24, 16, 3, 6)
        shares = []
        for j,alpha,risk in [(1,1/16,.008),(3,1/4,.003)]:
            vals = triple[..., j:j+2].mean(-1)-alpha*forks[..., 0, None]
            # Polarization keeps all distinct arms with their signs.
            pair = (vals.sum(-1)**2-(vals**2).sum(-1))/6
            b = tail(pair,risk,1e-9+(8*(1+alpha))**2*(h(276)+h(288)))
            net = original_contact - ((alpha-.5)*old_h+sqrt(a*b)) - error
            shares.append(max(0.,net)**2/(a*qcost))
    assert abs(old-.04447505481375174)<8e-13 and abs(shares[0]-.016979305982221922)<8e-13
    assert shares[1] == 0
    return {"A_upper": measured, "old": old, "far_added": shares[0], "near_added": shares[1],
            "orthogonal_sum": old+shares[0], "one_direction_joint_working_risk": .0585}


def ladders():
    root = HERE.parents[3] / "scalar"
    sys.path.insert(0, str(root))
    from mixed_wilson_measure import bar
    data = []
    expected = json.loads((OLD/"sewn.json").read_text())
    for i in range(16):
        path = OLD/"sewn"/f"ladder{i:02d}.txt.gz"
        pins = json.loads((HERE/"pins.json").read_text())["six_short_inputs"]
        assert sha256(path.read_bytes()).hexdigest()==pins[path.name]
        with gzip.open(path, "rt") as fp:
            fields = fp.readline().strip().split()[1:]
            meta = dict(zip(fields[::2], fields[1::2]))
            assert float(meta["beta"])==2.299188
            keys = ["L","T","K","warm","measured","stride","seed","hot","sewn"]
            assert [int(meta[k]) for k in keys]==[6,6,41,2048 if i<8 else 4096,6144,4,
                                                  9036312512008+i*104729,i%2,1]
            array = np.loadtxt(fp, usecols=range(1,42))
            assert array.shape==(1536,41)
            data.append(array)
    data = np.stack(data)
    log_z,_,influence = bar(data)
    jack = np.array([bar(np.delete(data,i,axis=0))[0] for i in range(16)])
    se = sqrt(15)*jack.std()
    for w in (128,256,512):
        blocks = influence.reshape(-1,w).mean(axis=1)
        se = max(se, blocks.std(ddof=1)/sqrt(len(blocks)))
    assert abs(se-expected["se_working"])<3e-12 and abs(log_z-expected["log_ratio"])<3e-12
    p = exp(log_z-student.isf(.015,15)*se)
    assert .675653956 < p < .675653957 and (1+.256**2)/(1+.256)**2 < p
    return {"ladders":16, "saved_rows":16*1536, "log_p":float(log_z),
            "working_se":float(se), "lower":float(p), "risk":.015}


if __name__ == "__main__":
    print(json.dumps({"four":four(),"six_short_circle":ladders()}, indent=2))
