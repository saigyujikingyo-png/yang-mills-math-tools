"""Generate the separately frozen sixteen-read six-cube rank fixture."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess

import numpy as np

from replay import build, replace_once, HERE, ROOT


def rank_build(directory):
    build(directory)
    content = (HERE/"observe.cpp").read_text()
    changes = [
        ('#include "../rest-pair/mirror.cpp"', '#include "'+str(ROOT/"rest-pair/mirror.cpp")+'"'),
        ('#include "../paired-prefix/field.hpp"', '#include "'+str(ROOT/"paired-prefix/field.hpp")+'"'),
        ("words=3, draws=8", "words=3, draws=16"),
        ("792815340621859ULL", "546283901724599ULL"),
        ("681924130527841ULL", "931750642811307ULL"),
        ("chain>=24||frames<1||frames>24", "chain>=32||frames<1||frames>48"),
    ]
    for old,new in changes:
        content=replace_once(content,old,new)
    source=directory/"rank.cpp"
    source.write_text(content)
    exe=directory/"rank"
    day=ROOT.parent/"2026-12-03/z2-color-paths"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(directory),"-I",str(day),str(source),"-o",str(exe)],check=True)
    return exe


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--jobs",type=int,default=10)
    parser.add_argument("--save",type=Path)
    args=parser.parse_args()
    directory=args.directory.resolve()
    directory.mkdir(parents=True,exist_ok=False)
    exe=rank_build(directory)
    def one(i):
        raw=subprocess.check_output([str(exe),"6",str(i),"48","fresh"])
        (directory/f"rank-{i:02}.bin").write_bytes(raw)
        return np.frombuffer(raw,dtype="<f8").reshape(48,60)
    with ThreadPoolExecutor(args.jobs) as pool:
        rows=np.array(list(pool.map(one,range(32))))
    if not np.isfinite(rows).all():
        raise ValueError("nonfinite chain")
    if args.save:
        with args.save.open("xb") as dest:
            np.savez_compressed(dest,frames=rows)
    else:
        with np.load(HERE/"rank.npz",allow_pickle=False) as saved:
            np.testing.assert_array_equal(rows,saved["frames"])
    print(rows.shape,sha256(rows.tobytes()).hexdigest(),flush=True)


if __name__=="__main__":
    main()
