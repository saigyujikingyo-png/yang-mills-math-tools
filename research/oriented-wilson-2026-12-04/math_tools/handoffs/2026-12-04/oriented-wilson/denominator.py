"""Generate independent source-square observations or read the saved opposite-arm measurements."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
CONTRACT = (HERE / "denominator-design.json").read_bytes()
assert sha256(CONTRACT).hexdigest() == "c23f438b5ec1eac0403ce86526f455327df32921599a97a6cadbd6ff42c029fa"
CONFIG = json.loads(CONTRACT)
FIELDS = [56, 50, 51, 52, 53, 54, 55, 62, 63]
ARCHIVE = HERE / "denominator-arms.npz"


def generate(jobs):
    old = HERE.parent / "measure44" / "replay.py"
    spec = importlib.util.spec_from_file_location("measure44", old)
    observer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(observer)
    cfg = CONFIG
    with tempfile.TemporaryDirectory() as temp:
        binary = observer.build(Path(temp))

        def one(chain):
            raw = observer.run_chain(binary, chain, cfg["frames"], cfg["warmup"],
                                     cfg["stride"], cfg["draws"], cfg["outer"], cfg["inner"])
            return raw[:, FIELDS]

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            return np.stack(list(pool.map(one, range(cfg["chains"]))))


def analyze(raw):
    cfg = CONFIG
    n = cfg["chains"]
    assert raw.shape == (n, cfg["frames"], len(FIELDS))
    assert np.isfinite(raw).all()
    fingerprints = raw[:, :, -2:].reshape(-1, 2)
    assert len(np.unique(fingerprints, axis=0)) == len(fingerprints)
    c = np.array([1, -44, 256]) / 256
    weights = [c[i]*c[j]*(1 if i == j else 2) for i in range(3) for j in range(i, 3)]
    np.testing.assert_allclose(raw[:, :, 1:7] @ weights, raw[:, :, 0], atol=2e-14, rtol=2e-13)
    with np.load(HERE / "denominator.npz", allow_pickle=False) as first:
        initial = first["frames"]
        np.testing.assert_array_equal(initial[:, :, 0], raw[:, :, 0])
        np.testing.assert_array_equal(initial[:, :, -2:], raw[:, :, -2:])
    values = raw[:, :, 0].mean(axis=1)
    mean = values.mean()
    error = values.std(ddof=1) / np.sqrt(n)
    upper = (mean + t.ppf(1-cfg["alpha_upper"], n-1)*error + 1e-9*(301/256)**2)*(1+.420**36)
    target = .000045117**2/.00540828
    return dict(mean=float(mean), chain_se=float(error), upper=float(upper),
                cutoff=target, certified_with_old_R_H=bool(0 < upper < target),
                even_chain_mean=float(values[::2].mean()), odd_chain_mean=float(values[1::2].mean()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    parser.add_argument("--jobs", type=int, default=12, choices=range(1, 33))
    args = parser.parse_args()
    if args.generate:
        results = generate(args.jobs)
        if ARCHIVE.exists():
            with np.load(ARCHIVE, allow_pickle=False) as previous:
                assert results.tobytes() == previous["frames"].tobytes()
        else:
            np.savez_compressed(ARCHIVE, frames=results)
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        print(json.dumps(analyze(archive["frames"]), indent=2))
