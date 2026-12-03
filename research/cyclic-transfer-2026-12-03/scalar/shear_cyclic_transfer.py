"""Pre-registered cyclic Wilson word, independent arms and same-wave field response."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student


ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT/"math_tools/handoffs/2026-12-03/cyclic-transfer"
PLAN = HERE/"design.json"
DATA = HERE/"validation.npz"
CPP = Path(__file__).with_suffix(".cpp")
UPSTREAM = CPP.with_name("shear_propagated_inner.cpp")
INPUTS = (PLAN, CPP, Path(__file__), UPSTREAM, CPP.with_name("mixed_paired_free_arc_boundary.cpp"),
          ROOT/"slabs/heatbath.cpp", CPP.with_name("shear_cyclic_fixture.py"))
SCHEDULE = json.loads(PLAN.read_text())["schedule"]
NAMES = ("A0", "A1", "A2", "A3", "A4", "b", "r", "cost", "saved", "score_square")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def manifest():
    return {str(p.relative_to(ROOT)): digest(p) for p in INPUTS}


def build(temp):
    assert digest(UPSTREAM) == "aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"
    head, sep, _ = UPSTREAM.read_text().partition("    // A source i steps")
    assert sep
    (temp/"cyclic-source.hpp").write_text(head+"};\n}\n")
    exe = temp/"cyclic"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(temp), "-I", str(CPP.parent), str(CPP), "-o", str(exe)], check=True)
    return exe


def chain(exe, index):
    keys = ("frames", "warmup", "stride", "draws", "outer", "inner")
    args = [str(index)]+[str(SCHEDULE[k]) for k in keys]
    values = np.loadtxt(BytesIO(subprocess.check_output([exe, *args])), delimiter=",")
    assert values.shape == (SCHEDULE["frames"], 22) and np.isfinite(values).all()
    assert (values[:, 0] == index).all() and np.array_equal(values[:, 1], np.arange(len(values)))
    return values[:, 2:].reshape(len(values), 2, 10)


def fixture():
    from .shear_cyclic_fixture import independent
    with TemporaryDirectory() as folder:
        controls = independent(build(Path(folder)))
    return {"inputs": manifest(), "controls": controls}


def read_data():
    assert manifest() == json.loads((HERE/"freeze.json").read_text())["inputs"]
    with np.load(DATA, allow_pickle=False) as archive:
        assert archive["freeze"].item() == digest(HERE/"freeze.json")
        frames = archive["frames"]
    assert frames.shape == (SCHEDULE["chains"], SCHEDULE["frames"], 2, 10)
    assert np.array_equal(frames[:, :, 0, 7:], frames[:, :, 1, 7:])
    assert (frames[:, :, :, 7] >= frames[:, :, :, 9]).all() and (frames[:, :, :, 8] >= 0).all()
    return frames


def sample(mode, workers):
    lock = HERE/"freeze.json"
    assert manifest() == json.loads(lock.read_text())["inputs"]
    n = SCHEDULE["chains"]
    if mode == "validation" and DATA.exists():
        raise FileExistsError(DATA)
    ids = [0, 1, n-2, n-1] if mode == "replay" else list(range(n))
    with TemporaryDirectory() as folder:
        exe = build(Path(folder))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            frames = np.stack(list(pool.map(lambda i: chain(exe, i), ids)))
    if mode == "validation":
        with DATA.open("xb") as f:
            np.savez_compressed(f, frames=frames, freeze=digest(lock))
    else:
        assert np.array_equal(frames.view(np.uint64), read_data()[ids].view(np.uint64))
    return {"chain_ids": ids, "frames": len(ids)*SCHEDULE["frames"], "sha256": digest(DATA)}


def report():
    frames = read_data()
    data = frames.mean(axis=1)
    h = (3+6*Q("2.299188"))/2
    cost = (32*h)**2 + 32*h*h/Q(".2402907280")
    bounds = [Q(256)]*5+[16*32*h, Q("48.5")*32*h, cost, cost, (32*h)**2]
    thermal = Q(".43")**27+Q(".43")**28
    risk = {"b": (.0075, "both"), "r": (.0075, "both"), "cost": (.004, "upper"),
            "saved": (.003, "lower"), "A1": (.004, "both"), "A0": (.003, "both"),
            "time": (.006, "both")}
    weights = {k: [Q(i == j) for j in range(10)] for i, k in enumerate(NAMES)}
    weights["time"] = [Q(0), Q(0), Q(9, 8*4096), Q(3, 2*4096), Q(1, 8192)]+[Q(0)]*5

    def describe(x):
        return {"mean": float(x.mean()), "se": float(x.std(ddof=1)/np.sqrt(len(x))),
                "cold": float(x[::2].mean()), "hot": float(x[1::2].mean())}

    rows = {}
    for name, w in weights.items():
        raw, layered = (data[:, i] @ np.array(w, float) for i in (0, 1))
        stat = describe(layered)
        stat["raw"] = describe(raw)
        if name in risk:
            alpha, side = risk[name]
            pad = sum(abs(a)*(b*thermal+Q(1, 10**10)) for a, b in zip(w, bounds))
            tail = alpha/2 if side == "both" else alpha
            width = student.isf(tail, len(raw)-1)*stat["se"]+float(pad)
            stat["pad"] = float(pad)
            if side != "upper":
                stat["lower"] = stat["mean"]-width
            if side != "lower":
                stat["upper"] = stat["mean"]+width
        rows[name] = stat

    def distance(label):
        return max(0., rows[label]["lower"], -rows[label]["upper"])

    s0 = rows["A0"]["upper"]
    s1 = max(0., rows["A1"]["lower"])
    assert 0 <= s1 <= s0 and s0 > 0
    jensen = (s1*(1.5+s1/s0))**2/(2*4096*s0)
    top = rows["cost"]["upper"]
    assert top > 0
    sym = distance("b")**2/(4096*top)
    matched = distance("r")**2/top
    gain = max(jensen, rows["time"]["lower"])
    return {"sha256": digest(DATA), "rows": rows, "time_jensen_lower": jensen,
            "time_gain_lower": gain, "D_sym_lower": sym, "D_matched_lower": matched,
            "same_y_extra_lower": gain+max(sym, matched)/2}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=["fixture", "validation", "report", "replay", "replay-all"])
    cli.add_argument("--jobs", type=int, default=6)
    args = cli.parse_args()
    if args.mode == "fixture":
        result = fixture()
    elif args.mode == "report":
        result = report()
    else:
        result = sample(args.mode, args.jobs)
    print(json.dumps(result, indent=2))
