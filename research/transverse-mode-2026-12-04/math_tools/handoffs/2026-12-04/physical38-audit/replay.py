"""Run the registered independent Wilson chains and verify the historical anchor."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("prefix34", HERE.parent / "prefix34-measure/produce.py")
original = module_from_spec(spec)
spec.loader.exec_module(original)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("need at least one worker")
    directory = args.directory.resolve()
    directory.mkdir(exist_ok=False)
    exe = original.build(directory, HERE / "observe.cpp")

    def sample(task):
        chain, anchor = task
        count = 1 if anchor else 12
        seed = original.DESIGN["fresh_outer_seed_base"] if anchor else 956001852761739
        raw = subprocess.check_output([str(exe), *map(str, (4, chain, count, 320, 5, seed))])
        result = np.frombuffer(raw, dtype="<f8").reshape(count, 15)
        if not np.isfinite(result).all():
            raise ValueError(f"nonfinite chain {chain}")
        print("anchor" if anchor else "chain", chain, flush=True)
        return result

    tasks = [(0, True)] + [(i, False) for i in range(16)]
    with ThreadPoolExecutor(args.jobs) as pool:
        values = dict(zip(tasks, pool.map(sample, tasks)))
    anchor = values[0, True][0]
    with np.load(original.HERE / "frames.npz", allow_pickle=False) as ref:
        np.testing.assert_allclose(anchor[12:], ref["fresh"][0,0,0,:3], rtol=0, atol=1e-13)
    frames = np.array([values[i, False] for i in range(16)])
    np.savez_compressed(directory / "frames.npz", frames=frames, anchor=anchor)


if __name__ == "__main__":
    main()
