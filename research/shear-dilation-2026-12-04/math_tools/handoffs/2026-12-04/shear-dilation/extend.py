"""Re-read two spatial offsets and add the second neighbour on the original coarse and fine seeds."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
UP = HERE.parent / "cone-shear"


def extend(upstream, scratch, jobs):
    spec = importlib.util.spec_from_file_location("frozen_build", upstream.parent / "prefix34-measure" / "produce.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    design = json.loads((upstream / "design.json").read_text())
    source = (upstream / "observe.cpp").read_bytes()
    assert sha256(source).hexdigest() == "a46ccdf4c67d5e867da9f4dcfa8b314ff1b104cbc0a5f93d4b045e2c3cd0f6fc"
    scratch.mkdir(exist_ok=False, parents=True)
    work = scratch.resolve()
    # Keep the compiler's relative includes and all original arithmetic.
    (work / "prefix34-measure").symlink_to((upstream.parent / "prefix34-measure").resolve(), target_is_directory=True)
    reader = work / "reader"
    reader.mkdir()
    for old, new, count in [(b"array<double,20>", b"array<double,30>", 2),
                             (b"shift:{0,1}", b"shift:{0,1,2}", 1),
                             (b"(n-2)*2+shift", b"(n-2)*3+shift", 1),
                             (b"out[col+10]", b"out[col+15]", 1)]:
        assert source.count(old) == count
        source = source.replace(old, new)
    observer = reader / "expanded.cpp"
    observer.write_bytes(source)
    exe = builder.build(work, observer)
    with np.load(upstream / "frames.npz", allow_pickle=False) as archived:
        original = {key: archived[key] for key in archived.files}
    tasks = [(l, n, w, i) for l,n,w,_ in design["boxes"] for i in range(design["chains"])]
    def read(task):
        l,n,w,i = task
        args = [l,n,w,i, design["frames"], design["warm"], design["stride"], design["seed"]]
        stream = subprocess.check_output([str(exe), *map(str,args)])
        samples = np.frombuffer(stream, "<f8").reshape(design["frames"],2,5,3)
        old = original[str(l)][i]
        if not np.isfinite(samples).all() or samples[..., :2].tobytes() != old.tobytes():
            raise ValueError(f"frozen frame mismatch {l}, {i}")
        return task, samples[...,2].copy()
    with ThreadPoolExecutor(jobs) as pool:
        frames = dict(pool.map(read, tasks))
    output = work / "second-neighbour.npz"
    np.savez_compressed(output, **{str(l): np.stack([frames[l,n,w,i] for i in range(design["chains"])]) for l,n,w,_ in design["boxes"]})
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--upstream", type=Path, default=UP)
    parser.add_argument("--jobs", type=int, default=4)
    parsed = parser.parse_args()
    result = extend(parsed.upstream, parsed.scratch, parsed.jobs)
    print(sha256(result.read_bytes()).hexdigest(), result)
