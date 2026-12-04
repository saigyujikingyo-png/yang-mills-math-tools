"""Rest-frame shear. Default: read the portable chain means, no simulation or writes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt, sqrt
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DAY = HERE.parent
DATA = HERE / "seed32-evidence-chains.json"
CHAIN_SHA256 = "fb092c32a7e22175c2cd03d5298ee9b695f0f4de095e577ec6a08c7f11575ced"
SOURCES = {
    "arm-plaquette/streams.json": "526a7a0c29123aaa8f775776260721ea03e04f63c9c53052ae1d0d6a5d5b88f0",
    "arm-plaquette/arms.cpp": "401f0321682f733f7214ad7782620b04b80a036c171bdc2dc1491b8a27e4b18e",
    "arm-plaquette/engine.py": "34759cc89b63270c3de0b57a53b80716457dfff7bf7ed45a6bcbc1e34fff9c44",
    "z2-color-paths/observe.cpp": "330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d",
    "z2-color-paths/confirm.cpp": "1f32abbaca3daa2727603c4e5c5257bbdc7ba7c7e6eb11fe69ef26c67ecf84b3",
    "cut-balance/star.hpp": "7542747f6e53e939f3ab0d69f87d4c1f3ca5ecbcb8cb97401cee5f58a98b5018",
    "z2-color-paths/confirm.npz": "8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476",
    "slow-source/magnetic.npz": "8f6b079f2dfe04d494743143e235bbd07ae47d3697b6332197de1d9e31eeb763",
    "cyclic-transfer/trial.npz": "7c940eff57d05d959474a7a85de5c2814e15087e4471ef45bb3123252593fe32",
    "cyclic-transfer/trial.json": "7e12663cbbc986f44611c15c0125dd697e0b5562c273810c5095eb1d52a6629d",
    "cyclic-transfer/trial-freeze.json": "722725088d8ae1511135cc283135282fcf4af98edb21331f0bbcaf61191f5ae3",
    "corner-team/seed32-evidence.cpp": "5112f2345a952617737ac46bbc4e712cb39696115effb2b035e58d690556ebe9",
    "../../../scalar/mixed_paired_free_arc_boundary.cpp": "b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78",
    "../../../scalar/shear_cyclic_trial.cpp": "bc204f0ce6403f46da53414d3f89434ba7aad73c41cf19f258b5127ffa680946",
    "../../../slabs/heatbath.cpp": "15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
}


def hash_file(path):
    return sha256(path.read_bytes()).hexdigest()


def check_inputs():
    for name, expected in SOURCES.items():
        if hash_file(DAY / name) != expected:
            raise ValueError(f"Input hash mismatch: {name}")


def replay_rectangles(folder, jobs):
    source = DAY / "z2-color-paths"
    header = (source / "observe.cpp").read_bytes().split(b"int main(int argc,char** argv)")[0]
    (folder / "z2-frozen-engine.hpp").write_bytes(header)
    exe = folder / "rectangles"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(folder), "-I", str(source), str(HERE / "seed32-evidence.cpp"),
                    "-o", str(exe)], check=True)

    def one(pair):
        side, chain = pair
        with (folder / f"R-{side}-{chain}.bin").open("xb") as handle:
            subprocess.run([str(exe), str(side), str(chain)], stdout=handle, check=True)

    with ThreadPoolExecutor(jobs) as pool:
        list(pool.map(one, [(side, chain) for chain in range(32) for side in (6, 4)]))


def frame_corr(a, b, lag):
    import numpy as np
    return ((a * np.roll(b, -lag, axis=1) + b * np.roll(a, -lag, axis=1)) / 2).mean((1, 2))


def read_arm(side, chain, directory, rectangles, baseline, anchors, hashes):
    import numpy as np
    path = directory / f"arm-{side}-{chain}.bin"
    if hash_file(path) != hashes[path.name]:
        raise ValueError(f"Outer stream mismatch: {path.name}")
    old = np.fromfile(path, dtype="<f8").reshape(96, 288 * 25)
    old = old[:, 7 * 288:].reshape(96, 288, 3, 6)
    m, d = old[..., 3], old[..., 5]
    path = rectangles / f"R-{side}-{chain}.bin"
    replay = np.fromfile(path, dtype="<f8").reshape(96, 288, 2, 3)
    r = replay[:, :, 1]
    u = r.mean(axis=2, keepdims=True)
    assert np.max(abs(m - replay[:, :, 0])) < 1e-13
    cm = lambda j: frame_corr(m, m, j)
    chi = (m.sum(axis=1)**2).mean(axis=1) / 288
    obs = np.stack([cm(0), chi, cm(1), cm(2)], axis=-1)
    assert np.max(abs(2.299188**2 * obs - baseline)) < 1e-13
    primitive = np.stack([np.stack([cm(j), frame_corr(m, r, j), frame_corr(r, r, j),
                                    frame_corr(u, u, j)], axis=-1) for j in range(7)], axis=1)
    # Separately archived observer on the same original frames. Numeric columns start at zero.
    assert np.max(abs(primitive[:, 2, :3] - anchors[:, [27, 28, 34]])) < 1e-13
    assert np.max(abs(primitive[:, 3, 1] - anchors[:, 36])) < 1e-13
    assert np.max(abs(primitive[:, 4, 0] - anchors[:, 45])) < 1e-13
    assert np.max(abs((primitive[:, 0, :3] + primitive[:, 2, :3]) / 2
                      - anchors[:, [55, 56, 58]])) < 1e-13
    conditioned = primitive.copy()
    conditioned[:, 1, 0] = frame_corr(m, d, 1)
    for j in range(1, 7):
        conditioned[:, j, 1] = frame_corr(d, r, j)
        if j >= 2:
            conditioned[:, j, 0] = frame_corr(d, d, j)
    return {"raw": primitive.mean(0).tolist(), "conditional": conditioned.mean(0).tolist()}


def extract(arms, rectangles):
    import numpy as np
    check_inputs()
    anchors = np.load(DAY / "z2-color-paths/confirm.npz", allow_pickle=False)["frames"]
    baseline = np.load(DAY / "slow-source/magnetic.npz", allow_pickle=False)["obs"]
    hashes = json.loads((DAY / "arm-plaquette/streams.json").read_text())
    runs = []
    for i, side in enumerate((4, 6)):
        rows = [read_arm(side, chain, arms, rectangles, baseline[i, chain], anchors[i, chain],
                         hashes) for chain in range(32)]
        runs.append(dict(side=side, period=288, frames=96, outer_seed=95383511820843, rows=rows))
    trial = np.load(DAY / "cyclic-transfer/trial.npz", allow_pickle=False)["frames"]
    assert trial.shape == (72, 64, 2, 23)
    means = trial.mean(axis=1)
    all_moments = np.concatenate((means[..., :12].reshape(72, 2, 4, 3),
                                  means[..., 19:23, None]), axis=-1)
    rows = [{"raw": row[0].tolist(), "conditional": row[1].tolist()} for row in all_moments]
    runs.append(dict(side=4, period=224, frames=64, outer_seed=839220314701351, rows=rows))
    return dict(beta="2.299188", columns=["MM", "MR", "RR", "UU"], inputs=SOURCES, runs=runs)


def linear_rows(maxlag):
    # Each coefficient multiplies one original vacuum moment (j, column).
    def delta(j, k):
        return {(j, k): F(1), (j+2, k): F(-1)}

    def add(*parts):
        result = {}
        for coeff, row in parts:
            for key, v in row.items():
                result[key] = result.get(key, 0) + coeff*v
        return {key: v for key, v in result.items() if v}

    a, c = F(3, 100), F(17, 16)
    D0, D1 = delta(0, 0), delta(1, 0)
    H0, H1 = delta(0, 1), delta(1, 1)
    h = add((1, H0), (-c, D0))
    k = add((1, H1), (-c, D1), (-a, h))
    v = add((1, D1), (-a, D0))
    cost = add((1, delta(0, 2)), (-1, delta(0, 3)), (-2*c, H0), (c*c, D0))
    res = {"D0": D0, "D1": D1, "t": v, "h": h, "k": k, "cost": cost}
    if maxlag >= 4:
        res["D2"] = delta(2, 0)
        res["Dcenter"] = add((1, delta(2, 0)), (-2*a, D1), (a*a, D0))
    return res


def interval(values, pad):
    n = len(values)
    mean = sum(values) / n
    var_of_mean = sum((x-mean)**2 for x in values) / (n*(n-1))
    digits = 10**16
    upper_se = F(isqrt(var_of_mean.numerator * digits**2 // var_of_mean.denominator)+1, digits)
    return (mean, mean-4*upper_se-pad, mean+4*upper_se+pad)


def times(x, y):
    vals = [a*b for a in x for b in y]
    return min(vals), max(vals)


def sq(x):
    return (0 if x[0] <= 0 <= x[1] else min(a*a for a in x), max(a*a for a in x))


def divide(x, y):
    assert y[0] > 0
    return times(x, (1/y[1], 1/y[0]))


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def compute(run, channel):
    side, length = run["side"], run["period"]
    rows = run["rows"]
    mat = [[[F.from_float(x) for x in row] for row in entry[channel]] for entry in rows]
    nlag = len(mat[0])
    exponent, rate = (8, F(43, 100)) if side == 4 else (6, F(27, 100))
    # Any |M|, |R|, |U| is at most 2 sqrt(V). Use 1e-10 per primitive for both
    # implementations; deterministic analytic four-link truncation is far smaller.
    thermal = [8*side**3 * rate**((length-j)//exponent) for j in range(nlag)]
    intervals, means, ses = {}, {}, {}
    for name, w in linear_rows(nlag-1).items():
        y = [sum(weight*data[j][k] for (j, k), weight in w.items()) for data in mat]
        pad = sum(abs(weight)*(thermal[j]+F(1, 10**10)) for (j, k), weight in w.items())
        mean, lo, hi = interval(y, pad)
        intervals[name] = (lo, hi)
        means[name] = mean
        ses[name] = sqrt(float(sum((z-mean)**2 for z in y)/(len(y)*(len(y)-1))))
    def outputs(i):
        one = (F(1), F(1))
        t, u, h = i["t"], i["D0"], i["h"]
        am = divide(t, u)
        alpha = tuple(F(3, 100)+z for z in am)
        gamma = tuple(F(17, 16)+z for z in divide(h,u))
        b = sub(i["k"], times(am, h))
        charge = sub(i["cost"], divide(sq(h), u))
        gain = divide(sq(b), charge)
        fixed_gain = divide(sq(b), i["cost"])
        result = dict(alpha=alpha, gamma=gamma, response=b, projected_cost=charge,
                      captured=gain, fixed_word_cost=i["cost"], fixed_word_captured=fixed_gain)
        if "D2" in i:
            d2 = sub(i["Dcenter"], divide(sq(t), u))
            e2 = i["D2"]
            result.update(d_squared=d2, e_squared=e2)
            if d2[0] > 0:
                result["captured_over_remaining"] = divide(gain, d2)
                result["fixed_captured_over_remaining"] = divide(fixed_gain, d2)
            if e2[0] > 0:
                result["captured_over_total"] = divide(gain, e2)
                second = sub(one, divide(sq(i["D1"]), times(u, e2)))
                lo, hi = divide(d2, e2)
                result["remaining_fraction"] = (max(lo, second[0]), min(hi, second[1]))
                low, high = F(7,200), F(3,80)
                result["low_mass_witness"] = sub(one, divide(alpha, (low,low)))
                num = sub(e2, times((high,high), i["D1"]))
                result["high_mass_witness"] = divide(num, times((1-high,1-high), u))
        return result
    ranges = outputs(intervals) if channel=="conditional" else None
    dots = outputs({k: (v, v) for k,v in means.items()})

    def direct_delta(j, col):
        return sum(data[j][col]-data[j+2][col] for data in mat)/len(mat)

    v0, v1 = direct_delta(0,0), direct_delta(1,0)
    cross0 = direct_delta(0,1)
    b = direct_delta(1,1)-(v1/v0)*cross0
    q = direct_delta(0,2)-direct_delta(0,3)-cross0**2/v0
    vopt = b/q
    assert b == dots["response"][0] and q == dots["projected_cost"][0]
    assert 2*vopt*b-vopt**2*q == dots["captured"][0]
    if nlag >= 5:
        assert direct_delta(2,0)-v1**2/v0 == dots["d_squared"][0]

    def mean_se(values):
        mean=sum(values)/len(values)
        se=sqrt(float(sum((z-mean)**2 for z in values)/(len(values)*(len(values)-1))))
        return [float(mean), se]
    moments=[mean_se([a[j][0] for a in mat]) for j in range(nlag)]
    delta_names=("MM","MR","RR","UU")
    delta={name:[mean_se([a[j][k]-a[j+2][k] for a in mat]) for j in range(nlag-2)]
           for k, name in enumerate(delta_names)}
    return dict(primitive_heat_max=float(max(thermal)), C=moments, delta_mean_se=delta, linear_mean_se={
        k:[float(m), ses[k]] for k, m in means.items()},
        point={k:float(v[0]) for k,v in dots.items()},
        working={k:[float(l),float(h)] for k,(l,h) in ranges.items()} if ranges else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-streams", type=Path, help="Existing arm-plaquette stream directory")
    parser.add_argument("--rectangles", type=Path, help="Existing same-seed rectangle stream directory")
    parser.add_argument("--replay", action="store_true", help="Rebuild both raw streams in a temporary directory")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--write-chains", type=Path, help="Write a newly extracted archive to a new path")
    args = parser.parse_args()
    if bool(args.verify_streams) != bool(args.rectangles) or (args.replay and args.verify_streams):
        parser.error("Supply both stream paths or --replay")
    if args.jobs < 1 or (args.write_chains and not (args.replay or args.verify_streams)):
        parser.error("A positive job count and original streams are required for extraction")
    if args.replay:
        check_inputs()
        with tempfile.TemporaryDirectory() as folder:
            folder=Path(folder)
            subprocess.run([sys.executable, "-B", str(DAY/"arm-plaquette/engine.py"), str(folder/"arms"),
                            "--jobs", str(args.jobs)], check=True)
            replay_rectangles(folder, args.jobs)
            record = extract(folder/"arms", folder)
    elif args.verify_streams:
        record = extract(args.verify_streams, args.rectangles)
    else:
        if hash_file(DATA) != CHAIN_SHA256:
            raise ValueError("Bundled chain archive hash mismatch")
        record = json.loads(DATA.read_text())
    if args.replay or args.verify_streams:
        payload = (json.dumps(record, separators=(",", ":"))+"\n").encode("utf-8")
        if sha256(payload).hexdigest() != CHAIN_SHA256:
            raise ValueError("Extracted chain means differ from the fixed payload")
        if args.write_chains:
            with args.write_chains.open("xb") as handle:
                handle.write(payload)
    assert record["inputs"] == SOURCES and record["columns"] == ["MM","MR","RR","UU"]
    assert [(r["side"],r["period"],r["frames"],len(r["rows"])) for r in record["runs"]] == [
        (4,288,96,32), (6,288,96,32), (4,224,64,72)]
    for run in record["runs"]:
        for mode in ("raw","conditional"):
            rows=compute(run,mode)
            print(json.dumps({"side":run["side"],"period":run["period"],"readout":mode,**rows},
                             ensure_ascii=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    main()
