"""Compile the unchanged CirclePair class without its CLI, then archive independent chains."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
DATA = HERE / 'mixed_paired_reflected_anchors_data'
EXECUTABLE = Path('/tmp/ym_reflected_anchors')


def compile_sampler():
    parent = HERE / 'mixed_paired_reflected_seams.cpp'
    source = parent.read_bytes()
    delimiter = b'\nint main(int argc,char** argv){'
    assert source.count(delimiter) == 1
    with tempfile.TemporaryDirectory(prefix='ym-anchor-') as directory:
        Path(directory, 'ym_reflected_seams_core.hpp').write_bytes(source.split(delimiter)[0]+b'\n')
        compiler = ['g++', '-O3', '-march=native', '-std=c++17', '-I', directory, '-I', HERE,
                    HERE/'mixed_paired_reflected_anchors.cpp', '-o', EXECUTABLE]
        subprocess.run(compiler, check=True)
    return [parent, HERE/'mixed_paired_internal_response.cpp', HERE.parent/'slabs/heatbath.cpp',
            HERE/'mixed_paired_reflected_anchors.cpp']


def produce(workers, directory):
    directory.mkdir(parents=True, exist_ok=True)
    sources = compile_sampler()
    check = subprocess.check_output([EXECUTABLE, 'check'], text=True)
    metadata = {'L': 12, 'm': 6, 'beta': 2.299188, 'strata': [0, .5], 'copies': 2,
                'times': [1, 4], 'records': 192, 'sweeps_between': 4,
                'cold': 'even id', 'warm_by_four_chain_cohort': [640, 768, 1280],
                'cohorts': ['training', 'holdout A', 'holdout B'],
                'geometry_checks': check,
                'source_sha256': {s.name: hashlib.sha256(s.read_bytes()).hexdigest() for s in sources}}
    info = directory/'run.json'
    if info.exists():
        assert json.loads(info.read_text()) == metadata
    else:
        info.write_text(json.dumps(metadata, indent=2)+'\n')

    def one(stratum, chain):
        destination = directory/f's{stratum}_c{chain:02d}.csv.gz'
        if destination.exists():
            raise FileExistsError(destination)
        warm = metadata['warm_by_four_chain_cohort'][chain//4]
        out = subprocess.check_output([EXECUTABLE, 'run', str(stratum), str(chain),
                                       str(warm), '192', '4'])
        assert len(out.splitlines()) == 193
        partial = destination.with_suffix('.part')
        partial.write_bytes(gzip.compress(out, compresslevel=6, mtime=0))
        partial.replace(destination)
        return destination.name

    start = time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = [pool.submit(one, s, c) for c in range(12) for s in (0, 1)]
        for job in as_completed(pending):
            print(f'{time.monotonic()-start:.1f} s {job.result()}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['build', 'run'])
    parser.add_argument('--workers', type=int, default=8, choices=range(1, 13))
    parser.add_argument('--directory', type=Path, default=DATA)
    args = parser.parse_args()
    if args.mode == 'build':
        compile_sampler()
        subprocess.run([EXECUTABLE, 'check'], check=True)
        subprocess.run([EXECUTABLE, 'bench'], check=True)
    else:
        produce(args.workers, args.directory)
