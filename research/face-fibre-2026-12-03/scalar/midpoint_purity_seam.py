"""Reproduce the 8-to-16 or 24-to-48 ordinary Wilson seam on the 4^3 box."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import exp, isfinite
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo

import numpy as np
from scipy.stats import t as student

from .mixed_paired_sewn import inspect
from .mixed_wilson_measure import load_chain


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "math_tools" / "frontier_2026"
DESIGN = DATA / "midpoint-purity-design.json"
ARCHIVE = DATA / "midpoint-purity-ladders.zip"


def arguments(design, i):
    warm = design["warm_first_eight"] if i < 8 else design["warm_last_eight"]
    return [design["windows"], warm, design["production_sweeps"], design["stride"],
            design["seed_base"] + i*design["seed_stride"], i % 2, design["spatial_side"],
            design["short_period"], float(F(design["coupling"]))]


def pack(directory, destination, design):
    with ZipFile(destination, "w") as archive:
        for i in range(design["ladders"]):
            name = f"ladder-{i:02d}.txt.gz"
            info = ZipInfo(name, date_time=(2026,12,2,0,0,0))
            info.external_attr = 0o100644 << 16
            archive.writestr(info,(directory/name).read_bytes())


def generate(directory, design, workers):
    directory.mkdir(parents=True,exist_ok=False)
    binary = directory / "sewn"
    subprocess.run(["g++","-O3","-march=native","-std=c++17",ROOT/"scalar"/"mixed_paired_sewn.cpp",
                    "-o",binary],check=True)
    subprocess.run([binary,"--check",str(design["spatial_side"]),str(design["short_period"])],
                   check=True, stdout=subprocess.DEVNULL)
    def one(i):
        raw = subprocess.check_output([binary,*map(str,arguments(design,i))])
        (directory/f"ladder-{i:02d}.txt.gz").write_bytes(gzip.compress(raw,mtime=0))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one,range(design["ladders"])))


def compute(archive, design):
    with TemporaryDirectory() as temp, ZipFile(archive) as z:
        names = [f"ladder-{i:02d}.txt.gz" for i in range(design["ladders"])]
        assert z.namelist() == names
        chains = []
        for i,name in enumerate(names):
            path = Path(temp)/name
            path.write_bytes(z.read(name))
            run = load_chain(path)
            meta = run["meta"]
            keys = ["K","warm","measured","stride","seed","hot","L","T"]
            want = arguments(design,i)
            assert [int(meta[k]) for k in keys] == want[:-1]
            assert F(meta["beta"]) == F(design["coupling"]) and meta["sewn"]=="1"
            assert run["score"].shape == (want[2]//want[3],want[0]) and np.isfinite(run["score"]).all()
            assert (run["swaps"][:,0] <= run["swaps"][:,1]).all()
            run["batch"] = "short warmup" if i<8 else "long warmup"
            chains.append(run)
        result=inspect(chains,ten_step_character=False)
    loglo=result["log_ratio"]-student.ppf(0.985,result["df"])*result["se_working"]
    lower=exp(loglo)
    if not isfinite(lower):
        raise ValueError("nonfinite working endpoint")
    return {"archive_sha256":sha256(archive.read_bytes()).hexdigest(),
            "short_purity":result["purity"],"log_estimate":result["log_ratio"],
            "se_working":result["se_working"],"one_sided_985_lower":lower,
            "rounded_lower_6dp":int(lower*10**6)/10**6,
            "working_lower_above_physical_range":lower>1,
            "min_adjacent_overlap":min(result["adjacent_overlap"]),
            "min_roundtrips_per_label":result["min_trips_per_label"],
            "hot_cold":result["hot_cold"],"half_log_ratio":result["temporal_half"],
            "log_by_warmup":result["batches"],"two_sided_95_raw":result["purity_t95_raw"],
            "per_ladder_logs":[r["log_ratio"] for r in result["per_chain"]]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct",action="store_true",help="24-to-48-step independent direct check")
    parser.add_argument("--archive",type=Path)
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--pack-from",type=Path)
    action.add_argument("--replay-to",type=Path)
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    design_path=DATA/"purity-direct-design.json" if args.direct else DESIGN
    default_archive=DATA/"purity-direct-ladders.zip" if args.direct else ARCHIVE
    design=json.loads(design_path.read_text())
    directory=args.pack_from or args.replay_to
    archive=args.archive or (directory/default_archive.name if directory else default_archive)
    if args.replay_to:
        generate(directory,design,args.workers)
    if directory:
        pack(directory,archive,design)
    print(json.dumps(compute(archive,design),indent=2))
