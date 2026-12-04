"""Rebuild the two retrospective Wilson cohorts from the immutable parent package."""
import argparse
import hashlib
import importlib.util
import json
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "shear-susceptibility.zip"
PARENT_SHA = "0dee690078d155e565017fc2f972aba7dbaad05f3fb750ced4b29097409ca32d"
MEASURE = "math_tools/handoffs/2026-12-04/measure43/"


def parent_bytes():
    data = PARENT.read_bytes()
    if hashlib.sha256(data).hexdigest() != PARENT_SHA:
        raise ValueError("parent ZIP checksum")
    return data


def load_reader(path):
    spec = importlib.util.spec_from_file_location("reciprocal_parent_reader", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def reproduce(output, jobs):
    with tempfile.TemporaryDirectory() as tmp, ZipFile(BytesIO(parent_bytes())) as archive:
        work = Path(tmp)
        for name in ["observe.cpp", "replay.py", "design.json", "engine.zip"]:
            (work/name).write_bytes(archive.read(MEASURE+name))
        design = json.loads((work/"design.json").read_bytes())
        with np.load(BytesIO(archive.read(MEASURE+"frames.npz")), allow_pickle=False) as saved:
            baseline = {side:saved[f"L{side}_N48"][:8] for side in (4,6)}
        original = (work/"observe.cpp").read_text()
        marker = "    return rows;"
        check_end = "\n}\n} // namespace shear"
        if original.count(marker) != 1 or original.count(check_end) != 1:
            raise ValueError("parent source anchor")
        source = work/"additional.cpp"
        extended = original.replace(marker, (HERE/"lags.inc").read_text()+"\n"+marker)
        source.write_text(extended.replace(check_end,"\n"+(HERE/"geometry.inc").read_text()+check_end))
        exe = load_reader(work/"replay.py").build(work, source)

        def replay(task):
            side, chain = task
            args = [side, 48, chain, design["frames"], design["warmup"], design["stride"],
                    design["inner_draws"], design["outer_seed"], design["inner_seed"]]
            data = subprocess.check_output([str(exe), *map(str,args)])
            modes = side//2+1
            width = 5*modes+4
            arr = np.frombuffer(data, dtype="<f8").reshape(design["frames"], width+23*modes)
            if arr[:,:width].tobytes() != baseline[side][chain].tobytes():
                raise ValueError(f"parent bytes differ for side {side} chain {chain}")
            if not np.array_equal(arr[:,:modes], arr[:,width:width+modes]):
                raise ValueError("separation two must repeat the old readout")
            if not np.isfinite(arr).all():
                raise ValueError("nonfinite extended row")
            return side, chain, arr

        tasks = [(side, chain) for chain in range(8) for side in (4,6)]
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            rows = list(pool.map(replay,tasks))
        arrays = {f"L{side}":np.stack([arr for s,c,arr in rows if s==side]) for side in (4,6)}
        if output.exists():
            with np.load(output,allow_pickle=False) as previous:
                if set(previous.files) != set(arrays) or any(
                    previous[key].tobytes() != val.tobytes() for key,val in arrays.items()
                ):
                    raise ValueError("extended frames differ")
        else:
            with output.open("xb") as sink:
                np.savez_compressed(sink,**arrays)
        print("384 frames, 16 complete original chains, all previous columns and both two-step readers matched",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,9),default=4)
    args = parser.parse_args()
    reproduce(args.output,args.jobs)
