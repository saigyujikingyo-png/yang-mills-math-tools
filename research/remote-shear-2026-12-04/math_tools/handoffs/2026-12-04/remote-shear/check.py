"""Replay the time-difference observables, finite-period floor, and radial checks."""
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from math import comb, gcd
from pathlib import Path
import subprocess
import sys

import mpmath as mp

HERE = Path(__file__).resolve().parent


def adjacent(moment, t, ell, radius):
    def paired(j):
        def sample(time):
            return moment(mp.sqrt(time**2 + (j * radius)**2))
        return sample(t) - 2 * sample(t + 1) + sample(t + 2)

    return mp.fsum((-1)**abs(j) * comb(2 * ell, ell + j) * paired(j)
                   for j in range(-ell, ell + 1))


def radial_test():
    with mp.workdps(115):
        for mass in (0, 1, 2):
            def w(r):
                return mp.exp(-mass * r) / r**8
            for ell in (0, 1, 2, 3):
                for radius in (mp.mpf(1), mp.mpf(3)/2):
                    t = mp.mpf(20000)
                    lower = adjacent(w, t, ell, radius)
                    upper = adjacent(w, t, ell+1, radius)
                    assert lower > 0 and upper > 0
                    measured = t*upper/(lower*(2*ell+1)*radius**2)
                    assert abs(measured - mass) < mp.mpf("0.003"), measured


def period_test():
    for period in range(2, 151):
        for step in range(1, period):
            order = period // gcd(period, step)
            phases = {(j*step % period)//gcd(period, step) for j in range(period)}
            assert len(phases) == order
            if order >= 4:
                assert 4*sum(order <= 3*j <= 2*order for j in phases) >= order
            else:
                assert {min(j,order-j) for j in phases if j} == {1}


def archive():
    path = HERE.parent / "spatial-prediction" / "check.py"
    spec = importlib.util.spec_from_file_location("previous_wilson_stage", path)
    previous = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(previous)
    print("stage 265 per-chord budget multiple", previous.affinity_reference())
    digest = sha256((HERE/"frames.npz").read_bytes()).hexdigest()
    assert digest == "ead0faf8751817f14ef22b3c426db1512ba26b8b4891efa088525a470e021548"
    subprocess.run([sys.executable, "-B", str(HERE/"analyze.py")], check=True)
    report = json.loads((HERE/"report.json").read_text())
    for side, box in report["boxes"].items():
        for lag, row in box["lags"].items():
            assert (row["excess_half"]["lower"] > 0) == (side in ("6","8") and lag=="2")


if __name__ == "__main__":
    for j in (2, 10, 1000):
        r = Fraction(j-1, j)
        same = (1+r*r)/2
        prediction = 2*r/(1+r*r)
        assert 1 - same*prediction**2 == (1-r*r)/(1+r*r)
    radial_test()
    period_test()
    archive()

