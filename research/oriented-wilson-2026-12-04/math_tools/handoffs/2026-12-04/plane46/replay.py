"""Rebuild the two frozen, oriented-plane Wilson forks in a fresh directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
DESIGN = "7e5915db8d0b6e74ae96e4f23aa5254dbcbfbe322529bd10fa2c2ff9e651cfd9"
ENGINE = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"


def build(work):
    source = HERE / 'wilson-inputs.zip'
    assert sha256(source.read_bytes()).hexdigest() == ENGINE
    with ZipFile(source) as bundle:
        for name in ('scalar/mixed_paired_free_arc_boundary.cpp', 'slabs/heatbath.cpp', 'field.hpp'):
            path = work / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(bundle.read(name))
    for side in (4, 6):
        exe = work / f'cube-{side}'
        subprocess.run(['g++', '-std=c++17', '-O3', '-ffp-contract=off', '-fno-tree-vectorize',
                        f'-DSIDE={side}', '-I', str(work), str(HERE / 'observe.cpp'), '-o', str(exe)], check=True)
        subprocess.run([str(exe), '--geometry'], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--mode', choices=('sample', 'full', 'produce'), default='sample')
    parser.add_argument('--jobs', type=int, choices=range(1, 17), default=8)
    args = parser.parse_args()
    design = (HERE / 'design.json').read_bytes()
    assert sha256(design).hexdigest() == DESIGN
    cfg = json.loads(design)['cohorts']
    work = args.directory.resolve()
    work.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    build(work)
    with np.load(HERE / 'legacy.npz', allow_pickle=False) as arch:
        ids = arch['ids']
    if args.mode != 'produce':
        with np.load(HERE / 'frames.npz', allow_pickle=False) as arch:
            expected = arch['frames']
    selection = (0, 7) if args.mode == 'sample' else range(8)
    def job(side, chain):
        run = cfg['four' if side == 4 else 'six']
        fields = [chain, cfg['frames'], run['warmup'], run['stride'], run['outer'], cfg['new_inner']]
        raw = subprocess.check_output([str(work / f'cube-{side}'), *map(str, fields)])
        rows = np.frombuffer(raw, dtype='<f8').reshape(cfg['frames'], 16)
        assert np.isfinite(rows).all()
        idx = (side - 4) // 2
        np.testing.assert_array_equal(rows[:, :2], ids[idx, chain])
        if args.mode != 'produce':
            np.testing.assert_array_equal(rows, expected[idx, chain])
        np.save(work / f'chain-{side}-{chain}.npy', rows)
        return (side, chain), rows
    saved = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(job, side, ch) for ch in selection for side in (4, 6)]
        for done in as_completed(tasks):
            key, value = done.result()
            saved[key] = value
            print(f'Checked L={key[0]} chain={key[1]} after {time.monotonic()-started:.1f}s', flush=True)
    data = np.stack([[saved[side, ch] for ch in selection] for side in (4, 6)])
    if args.mode == 'produce':
        np.savez_compressed(work / 'frames.npz', frames=data)
    print('frame bytes SHA256', sha256(data.tobytes()).hexdigest())


if __name__ == '__main__':
    main()
