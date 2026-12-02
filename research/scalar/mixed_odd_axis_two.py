"""Independent five-site two-step axial Wilson seam measurement."""

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from scipy.stats import t as student

if __package__:
    from . import mixed_volume_partition as volume
    from .mixed_wilson_measure import bar, load_chain, round_trips
else:
    import mixed_volume_partition as volume
    from mixed_wilson_measure import bar, load_chain, round_trips


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "mixed_odd_axis_two_data"
SAMPLER = ROOT / "mixed_wilson_measure.cpp"
BINARY = "/tmp/ym-five-axis-two-20261129"
BETA = 2.299188
DESIGN = {
    "pilot": (1749310007, 2, 256, 512, 2),
    "a": (1767530007, 6, 8192, 32768, 4),
    "b": (1790570007, 6, 16384, 32768, 4),
}


def build(binary):
    source = SAMPLER.read_text()
    entry = "int main(int argc,char** argv) {"
    assert source.count(entry) == 1
    extra = '''
        if(argc==2 && std::string(argv[1])=="--check-five-two") {
            Random rng(7819347);
            seam::Geometry(5,5,0,2).check(rng);
            std::cout<<"5^4 +2 branch 0: both twisted endpoints, gauge, all 2500 staples passed"<<std::endl;
            return 0;
        }
    '''
    source = source.replace(entry, entry + extra)
    source = source.replace('"../slabs/heatbath.cpp"', json.dumps(str(ROOT.parent / "slabs/heatbath.cpp")))
    with tempfile.TemporaryDirectory() as directory:
        unit = Path(directory) / "five.cpp"
        unit.write_text(source)
        subprocess.run(["g++", "-O3", "-std=c++17", "-march=native", "-DNDEBUG",
                        str(unit), "-o", binary], check=True)
    subprocess.run([binary, "--check-five-two"], check=True)


def sample(binary, names, workers):
    if not 1 <= workers <= 6:
        raise ValueError("Use one to six simultaneous ladders.")
    windows = 17 if names == ["pilot"] else pilot_decision()["production_windows"]
    jobs = [(name, i) for i in range(max(DESIGN[n][1] for n in names))
            for name in names if i < DESIGN[name][1]]
    for name in names:
        (DATA / name).mkdir(parents=True, exist_ok=True)
    if any((DATA / name / f"path0-chain{i:02d}.txt.gz").exists() for name, i in jobs):
        raise FileExistsError("Raw archives already exist in the requested cohort.")

    def run_one(job):
        name, i = job
        base, _, warm, measured, stride = DESIGN[name]
        seed = base + 104729 * i
        cfg = [binary, 5, 5, BETA, 0, windows, warm, measured, stride, seed, i % 2, 2]
        start = time.monotonic()
        proc = subprocess.run(list(map(str, cfg)), capture_output=True, check=True)
        path = DATA / name / f"path0-chain{i:02d}.txt.gz"
        path.write_bytes(gzip.compress(proc.stdout, compresslevel=6, mtime=0))
        print(f"{name}/{path.name} {time.monotonic() - start:.1f} s", flush=True)

    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(run_one, jobs))


def chains(names, windows):
    result = []
    for name in names:
        base, count, warm, measured, stride = DESIGN[name]
        for i in range(count):
            file = DATA / name / f"path0-chain{i:02d}.txt.gz"
            c = load_chain(file)
            m = c["meta"]
            keys = ("L", "T", "branch", "shift", "K", "warm", "measured", "stride", "seed", "hot")
            settings = (5, 5, 0, 2, windows, warm, measured, stride, base + 104729 * i, i % 2)
            if (tuple(int(m[k]) for k in keys) != settings or float(m["beta"]) != BETA or
                    c["score"].shape != (measured // stride, windows)):
                raise ValueError(f"Registered run differs in {file}")
            c["raw"] = str(file.relative_to(DATA))
            result.append(c)
    if len({c["meta"]["seed"] for c in result}) != len(result):
        raise ValueError("Duplicate seed")
    return result


def pilot_decision():
    data = chains(["pilot"], 17)
    _, overlap, _ = bar(np.stack([c["score"] for c in data]))
    attempts = np.sum([c["swaps"] for c in data], axis=0)
    rates = attempts[:, 0] / attempts[:, 1]
    return dict(minimum_overlap=float(min(overlap)), median_swap=float(np.median(rates)),
                production_windows=17 if min(overlap) >= 0.18 and np.median(rates) >= 0.15 else 25)


def reflection_check():
    """Construct both oriented twisted tori, their reflection and independent vertex gauges."""
    side = 5
    shape = (side,) * 4
    sites = np.indices(shape).reshape(4, -1).T
    volume = len(sites)
    zero = np.flatnonzero(sites[:, 0] == 0)
    end = np.flatnonzero(sites[:, 0] == side - 1)
    imaginary_sign = np.array([1.0, -1.0, -1.0, -1.0])

    def index(points):
        return np.ravel_multi_index((points % side).T, shape)

    def head(axis, twist=0, count=1):
        v = sites.copy()
        v[:, axis] += count
        if axis == 0:
            v[end, 1] += twist
        return index(v)

    def product(a, b):
        scalar = (a[..., 0]*b[..., 0] - np.sum(a[..., 1:]*b[..., 1:], axis=-1))[..., None]
        vec = a[..., 0, None]*b[..., 1:] + b[..., 0, None]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
        return np.concatenate((scalar, vec), axis=-1)

    def action(field, twist):
        h = [head(d, twist) for d in range(4)]
        value = 0.
        for i in range(4):
            for j in range(i+1, 4):
                a = product(field[:, i], field[h[i], j])
                b = product(field[:, j], field[h[j], i])
                value += np.einsum("ij,ij->", a, b)
        return value

    def reflect(field):
        reflected = sites.copy()
        reflected[:, 1] *= -1
        out = field[index(reflected)].copy()
        reflected[:, 1] -= 1
        out[:, 1] = field[index(reflected), 1] * imaginary_sign
        return out

    def glue(field, sign):
        origin = zero
        line = field[end, 0].copy()
        for _ in range(2):
            target = head(1, count=sign)[origin]
            step = field[origin, 1] if sign == 1 else field[target, 1]*imaginary_sign
            line = product(line, step)
            origin = target
        out = field.copy()
        out[end, 0] = line
        return out

    def gauge(field, g, twist):
        return np.stack([product(product(g, field[:, d]), g[head(d, twist)]*imaginary_sign)
                         for d in range(4)], axis=1)

    rng = np.random.default_rng(14597193)
    maxima = dict(reflected_ordinary_action=0., reflected_twisted_action=0.,
                  intertwining_links=0., twisted_gauge_action=0.,
                  equivariant_gluing_links=0., reflected_interpolation=0.)
    for _ in range(6):
        u = rng.normal(size=(volume, 4, 4))
        u /= np.linalg.norm(u, axis=2, keepdims=True)
        g = rng.normal(size=(volume, 4))
        g /= np.linalg.norm(g, axis=1, keepdims=True)
        r = reflect(u)
        plus, minus = glue(u, 1), glue(r, -1)
        base, other = action(u, 0), action(r, 0)
        fav, rev = action(plus, 2), action(minus, -2)
        gauged_plus, gauged_minus = gauge(plus, g, 2), gauge(minus, g, -2)
        values = dict(reflected_ordinary_action=abs(base - other), reflected_twisted_action=abs(fav - rev),
                      intertwining_links=np.max(np.abs(reflect(plus) - minus)),
                      twisted_gauge_action=max(abs(action(gauged_plus, 2) - fav),
                                              abs(action(gauged_minus, -2) - rev)),
                      equivariant_gluing_links=max(np.max(np.abs(glue(gauge(u, g, 0), 1) - gauged_plus)),
                                                   np.max(np.abs(glue(gauge(r, g, 0), -1) - gauged_minus))),
                      reflected_interpolation=abs((.63*base + .37*fav) - (.63*other + .37*rev)))
        maxima = {key:float(max(old, values[key])) for key, old in maxima.items()}
    if any(x > 1e-9 for x in maxima.values()):
        raise ArithmeticError(maxima)
    return dict(draws=6, seed=14597193, tolerance=1e-9, max_residuals=maxima)


def analyze_group(names, windows):
    data = chains(names, windows)
    score = np.stack([c["score"] for c in data])
    rows = len(score[0])
    stride = int(data[0]["meta"]["stride"])
    count = len(data)
    log_ratio, overlap, influence = bar(score)
    skipped, skip_overlap, skip_influence = bar(score, 2)
    leave = np.array([bar(np.delete(score, i, axis=0))[0] for i in range(count)])
    leave_skip = np.array([bar(np.delete(score, i, axis=0), 2)[0] for i in range(count)])
    block = volume.block_errors(influence, stride)
    jk = volume.jackknife(leave)
    se = max(jk, *block.values())
    skip_se = max(volume.jackknife(leave - leave_skip),
                  *volume.block_errors(influence - skip_influence, stride).values())
    crit = student.ppf(.975, count-1)
    lower, upper = log_ratio - crit*se, log_ratio + crit*se
    parts = [score[:, :rows//2], score[:, rows//2:]]
    halves = np.array([[bar(s)[0] for s in part] for part in parts])
    diff = halves[1] - halves[0]
    diff_se = float(diff.std(ddof=1) / math.sqrt(count))
    starts = np.array([int(c["meta"]["hot"]) for c in data], dtype=bool)
    individual = np.array([bar(s)[0] for s in score])
    hotcold = [individual[mask] for mask in (~starts, starts)]
    start_diff = volume.compare_points(*[group.mean() for group in hotcold],
                                       *[group.std(ddof=1) / math.sqrt(len(group)) for group in hotcold],
                                       [len(group)-1 for group in hotcold])
    swaps = np.sum([c["swaps"] for c in data], axis=0)
    rates = swaps[:, 0] / swaps[:, 1]
    plaq = np.stack([c["plaquette"] for c in data])
    p_se = []
    for x in plaq.transpose(2, 0, 1):
        p_se.append(max(x.mean(axis=1).std(ddof=1)/math.sqrt(count), *volume.block_errors(x, stride).values()))
    runs = []
    for i, c in enumerate(data):
        trips = round_trips(c["labels"], windows)
        runs.append(dict(raw=c["raw"], seed=int(c["meta"]["seed"]), hot=bool(starts[i]),
                         archive_sha256=hashlib.sha256((DATA/c["raw"]).read_bytes()).hexdigest(),
                         log_ratio=individual[i], halves=list(halves[:,i]),
                         trips=int(trips.sum()), min_per_label=int(trips.min()), max_per_label=int(trips.max())))
    reverse = bar(-score[..., ::-1])[0]
    if abs(reverse + log_ratio) > 2e-9:
        raise ValueError("Forward and reversed BAR disagree.")
    return dict(groups=names, ladders=count, df=count-1, log_ratio=log_ratio, se=se,
                log_interval=[lower, upper], ratio=math.exp(log_ratio), ratio_delta_se=math.exp(log_ratio)*se,
                ratio_interval=[math.exp(lower), math.exp(upper)], jk=jk, blocks=block,
                overlap=overlap.tolist(), swaps=rates.tolist(), skip_log=skipped,
                paired_skip_difference=log_ratio-skipped, paired_skip_se=skip_se,
                min_skip_overlap=min(skip_overlap), cold_hot=[bar(score[~starts])[0], bar(score[starts])[0]],
                reversed_bar_log=reverse,
                hot_minus_cold_test=start_diff, first_last=[bar(p)[0] for p in parts],
                last_minus_first_test=dict(difference=float(diff.mean()), se=diff_se,
                    p_two_sided=2*student.sf(abs(diff.mean())/diff_se, count-1) if diff_se else 1.),
                switches_count_include_warmup=False, per_chain=runs,
                plaquette_mean=plaq.mean(axis=(0, 1)).tolist(), plaquette_se=p_se)


def report():
    pilot = pilot_decision()
    k = pilot["production_windows"]
    summaries = {n:analyze_group([n], k) for n in ("a", "b")}
    a, b = summaries["a"], summaries["b"]
    comparison = volume.compare_points(a["log_ratio"], b["log_ratio"], a["se"], b["se"], [a["df"], b["df"]])
    pooled = analyze_group(["a", "b"], k)
    previous_seeds = []
    previous_headers = 0
    for name in ("production_a", "production_b"):
        base, count, *_ = volume.REGISTERED[name]
        for path_id in range(2):
            for i in range(count):
                seed = base + 10000019*path_id + 104729*i
                previous_seeds.append(seed)
                path = volume.DATA/name/f"path{path_id}-chain{i:02d}.txt.gz"
                if path.exists():
                    with gzip.open(path, "rt") as stream:
                        tokens = stream.readline().split()[1:]
                    if int(dict(zip(tokens[::2], tokens[1::2]))["seed"]) != seed:
                        raise ValueError(f"Archived reference seed differs in {path}")
                    previous_headers += 1
    seeds = [run["seed"] for run in pooled["per_chain"]]
    if set(previous_seeds).intersection(seeds):
        raise ValueError("Seed shared with an archived one-step path.")
    persistent = []
    for diagnostic in ("hot_minus_cold_test", "last_minus_first_test"):
        x, y = a[diagnostic], b[diagnostic]
        if max(x["p_two_sided"], y["p_two_sided"]) < .05 and x["difference"]*y["difference"] > 0:
            persistent.append(diagnostic)
    envelopes = [min(x["ratio_interval"][0] for x in summaries.values()),
                 max(x["ratio_interval"][1] for x in summaries.values())]
    unsafe = comparison["p_two_sided"] < .05 or bool(persistent)
    source_files = [SAMPLER, ROOT/"mixed_wilson_measure.py", ROOT/"mixed_volume_partition.py",
                    ROOT.parent/"slabs/heatbath.cpp", Path(__file__), DATA/"design.md"]
    hashes = {s.name:hashlib.sha256(s.read_bytes()).hexdigest() for s in source_files}
    data = dict(L=5, N=5, beta=BETA, displacement=[2, 0, 0], pilot=pilot, sha256=hashes, batches=summaries,
                pooled=pooled, b_minus_a_welch=comparison, persistent_diagnostics=persistent,
                old_one_step_ladder_seeds=previous_seeds, old_headers_verified=previous_headers,
                new_seeds_disjoint=True,
                batch_envelope=envelopes, primary_reporting="separate_batches" if unsafe else "pooled",
                interval_for_report=envelopes if unsafe else pooled["ratio_interval"])
    previous_result = volume.DATA/"combined.json"
    if previous_result.exists():
        old = json.loads(previous_result.read_text())["paths"][0]
        data["supplementary_ordinary_plaquette_new_minus_old"] = volume.compare_points(
            old["endpoint_plaquettes"][0], pooled["plaquette_mean"][0],
            old["endpoint_plaquette_ses"][0], pooled["plaquette_se"][0], [old["df"], pooled["df"]])
    write_json(DATA/"results.json", data)
    for group in (a, b, pooled):
        print(f"{group['groups']} log={group['log_ratio']:.7f} +/- {group['se']:.7f}, "
              f"ratio={group['ratio']:.7f}, 95% {group['ratio_interval']}")
    print("batch Welch:", comparison, "persistent diagnostics:", persistent)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary", default=BINARY)
    q = p.add_subparsers(dest="cmd", required=True)
    q.add_parser("build")
    r = q.add_parser("sample")
    r.add_argument("batches", nargs="+", choices=tuple(DESIGN))
    r.add_argument("--workers", type=int, default=6)
    q.add_parser("pilot")
    q.add_parser("geometry")
    q.add_parser("analyze")
    a = p.parse_args()
    if a.cmd == "build":
        build(a.binary)
    elif a.cmd == "sample":
        sample(a.binary, a.batches, a.workers)
    elif a.cmd == "pilot":
        result = pilot_decision()
        write_json(DATA / "pilot.json", result)
        print(json.dumps(result))
    elif a.cmd == "geometry":
        result = reflection_check()
        write_json(DATA / "geometry.json", result)
        print(json.dumps(result))
    elif a.cmd == "analyze":
        report()


if __name__ == "__main__":
    main()
