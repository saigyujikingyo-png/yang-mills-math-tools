"""Run and analyze fixed-endpoint projected Wilson bridge replicas."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.stats import t as student


DATA = Path(__file__).resolve().parent / "mixed_paired_mirror_wilson_data"
LAGS = (0, 1, 4, 12)
MOMENTS = ("U2", "U3", "U22", "U32", "U33")
RAW = [f"{name}_{m}" for m in LAGS for name in MOMENTS]
RAW += ["plaq", "circle_integrated", "circle_draw", "left_minus_right2", "left_minus_right3"]
BASE = {"a": 9184062700016, "b": 9867112840016}
WARM = {"a": 8192, "b": 16384}
COUNT = 65536
PANELS = (512, 2048, 8192)
TAIL = .05 / 32


def filename(batch, i):
    return DATA / batch / f"chain{i:02d}.txt.gz"


def seed(batch, i):
    return BASE[batch] + 104729 * i


def read(batch, i):
    with gzip.open(filename(batch, i), "rt") as stream:
        meta = stream.readline().split()[1:]
        header = dict(zip(meta[::2], map(float, meta[1::2])))
        assert header == dict(N=8, L=2, beta=2.299188, warm=WARM[batch], count=COUNT,
                              chain=i, seed=seed(batch, i), hot=i % 2, stride=32, block=8, clones=4)
        assert stream.readline().split() == ["#", "sweep", *RAW]
        values = np.loadtxt(stream)
    assert values.shape == (COUNT // 256, len(RAW) + 1)
    np.testing.assert_array_equal(values[:, 0], np.arange(256, COUNT + 1, 256))
    x = values[:, 1:]
    assert np.all(np.isfinite(x)) and np.all(x[:, :5] >= -1e-12)
    assert np.max(abs(x[:, :-2])) <= 1 + 1e-10
    assert np.min(x[:, :20]) >= -1/3 - 1e-10
    return x


def run(binary, workers):
    if not 1 <= workers <= 4:
        raise ValueError("use one to four workers")
    for batch in BASE:
        (DATA / batch).mkdir(exist_ok=True)
    start = monotonic()

    def measure(key):
        batch, i = key
        target = filename(batch, i)
        if target.exists():
            read(batch, i)
            return
        data = subprocess.check_output([binary, *map(str, (WARM[batch], COUNT, i, seed(batch, i)))])
        tmp = target.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(data, mtime=0))
        tmp.replace(target)
        read(batch, i)
        print(batch, i, f"{monotonic()-start:.1f}s", flush=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(measure, [(batch, i) for i in range(8) for batch in BASE]))


def derive(x):
    names = list(RAW)
    extra = []
    for m in LAGS:
        part = x[:, :, RAW.index(f"U3_{m}")] + x[:, :, RAW.index(f"U32_{m}")]
        names.append(f"sum_{m}")
        extra.append(part)
    for label in ("U2", "U3", "U22", "sum"):
        names.append(f"drop_{label}")
        if label == "sum":
            extra.append(extra[0] - extra[3])
        else:
            extra.append(x[:, :, RAW.index(f"{label}_0")] - x[:, :, RAW.index(f"{label}_12")])
    names.append("circle_integrated_minus_draw")
    extra.append(x[:, :, RAW.index("circle_integrated")] - x[:, :, RAW.index("circle_draw")])
    return names, np.concatenate([x, np.stack(extra, axis=-1)], axis=-1)


def summary_stats(x):
    n, blocks, dim = x.shape
    cm = x.mean(axis=1)
    cov = {"chain": np.cov(cm, rowvar=False, ddof=1) / n}
    for width in PANELS:
        size = width // 256
        panel = x.reshape(n, blocks // size, size, dim).mean(axis=2)
        cov[str(width)] = sum(np.cov(z, rowvar=False, ddof=1) for z in panel) / (panel.shape[1]*n*n)
    se = np.sqrt(np.maximum.reduce([v.diagonal() for v in cov.values()]))
    return dict(mean=cm.mean(axis=0), se=se, n=n, df=n-1, chain_means=cm, covariance=cov)


def diff(a, b):
    d = a["mean"] - b["mean"]
    se = np.hypot(a["se"], b["se"])
    return dict(difference=d, se=se, standardized=d/se)


def certificates(u, z, summ):
    u = float(np.clip(u, 0., 1.))
    z = float(np.clip(z, 0., 1.))
    first = (1-u)/2
    inherited = .5*((1-z)/(1+2*u+z))**2
    three = max(0., .5-2*max(0., summ))
    return dict(first=first, second_from_prefix=inherited, second_from_long_arm=three,
                second=max(three, inherited))


def finite_transfer_check():
    """Check both noncentral cut identities by an independent eight-state trace."""
    shifts = [np.eye(8)[np.arange(8)^g] for g in range(4)]
    zero = sum(shifts)/4
    char = (shifts[0]-shifts[1]-shifts[2]+shifts[3])/4
    rng = np.random.default_rng(837511)
    builder = rng.uniform(size=(8, 8))
    gram = builder.T@builder
    positive = sum(u@gram@u.T for u in shifts)
    t = .7*np.eye(8)+.3*positive/np.linalg.eigvalsh(positive)[-1]
    power = lambda n: np.linalg.matrix_power(t, n)
    s2, d2 = power(2)@zero, power(2)@char
    s3, d3 = t@s2, t@d2
    f1 = .5*(s2+d2*d2/s2)
    c = t@f1
    e = (t@(d2*d2/s2))/s3
    y = (d3/s3)**2
    def law(arm, middle):
        a = np.einsum("iz,jz,ij->ijz", arm, arm, middle)
        return a/a.sum()
    mu = law(s3, power(2)@zero)
    gamma = law(c, power(2))
    avg = lambda weight,a,b: np.einsum("ijz,iz,jz->",weight,a,b)
    one = np.ones_like(e)
    p = avg(gamma,.5*(1-(d3/c)**2),one)
    den = avg(mu,1+e,1+e)
    formula = .5-2*avg(mu,y/(1+e),1+e)/den
    prefix = .5*((1-avg(mu,e,e))/den)**2
    p0 = .5*(1-avg(mu,e,one))
    h0 = avg(law(s2, power(4)),.5*(1-(d2/s2)**2),.5*(1-(d2/s2)**2))
    ratio = 1-2*p0+h0
    np.testing.assert_allclose((p,prefix,den),(formula,.5*((p0-h0)/ratio)**2,4*ratio),atol=1e-13)
    assert np.max(y-e)<1e-12 and prefix<=p+1e-13
    return dict(pi0=p0, true_pi1=p, exact_formula=formula, prefix_lower=prefix)


def report(x, hot, names):
    d = summary_stats(x)
    q = student.ppf(1-TAIL, d["df"])
    slots = [f"{label}_{m}" for m in (0, 12) for label in (*MOMENTS, "sum")]
    slots += ["drop_" + s for s in ("U2", "U3", "U22", "sum")]
    assert len(slots) == 16
    box = {s: d["mean"][names.index(s)] + np.array([-q, q])*d["se"][names.index(s)] for s in slots}
    d["working_intervals"] = box
    d["lower_certificates"] = {}
    for m in (0, 12):
        d["lower_certificates"][m] = certificates(*[box[f"{key}_{m}"][1] for key in ("U2", "U22", "sum")])
    d["point_certificates"] = {m: certificates(*[d["mean"][names.index(f"{s}_{m}")] for s in ("U2", "U22", "sum")])
                                for m in LAGS}
    d["hot_minus_cold"] = diff(summary_stats(x[hot]), summary_stats(x[~hot]))
    split = x.shape[1]//2
    pair = x[:, split:].mean(axis=1)-x[:, :split].mean(axis=1)
    se = pair.std(axis=0, ddof=1)/np.sqrt(len(pair))
    d["late_minus_early"] = dict(difference=pair.mean(axis=0), se=se, standardized=pair.mean(axis=0)/se)
    return d


def normalize(value):
    if isinstance(value, (np.ndarray, np.generic)):
        return value.tolist()
    raise TypeError(type(value).__name__)


def summarize():
    whole = []
    by_batch = {}
    for b in BASE:
        raw = np.stack([read(b, i) for i in range(8)])
        names, x = derive(raw)
        whole.append(x)
        by_batch[b] = report(x, np.arange(8) % 2 == 1, names)
    combined = report(np.concatenate(whole), np.tile(np.arange(8) % 2 == 1, 2), names)
    combined["b_minus_a"] = diff(by_batch["b"], by_batch["a"])
    data = dict(columns=names, box="2^3x8", beta=2.299188, raw_block_width=256, primary_tail=TAIL,
                batches=by_batch, combined=combined)
    tmp = DATA / "summary.partial"
    tmp.write_text(json.dumps(data, default=normalize, indent=2, allow_nan=False)+"\n")
    tmp.replace(DATA / "summary.json")
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", metavar="BINARY")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--check-algebra", action="store_true")
    opts = parser.parse_args()
    if opts.check_algebra:
        print(finite_transfer_check())
        raise SystemExit(0)
    if opts.run:
        run(opts.run, opts.workers)
    out = summarize()
    print("working lower endpoints", out["combined"]["lower_certificates"])
