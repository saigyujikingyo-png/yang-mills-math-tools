"""Generate independent periodic endpoint profiles for the two internal bridges."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import subprocess


DATA = Path(__file__).with_name('mixed_paired_internal_bridges_data')


def path(m, chain):
    return DATA/f'circle_m{m}_c{chain:02d}.csv.gz'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('binary')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if not 1 <= args.workers <= 8:
        parser.error('workers must be between 1 and 8')
    DATA.mkdir(exist_ok=True)
    def one(job):
        m, chain = job
        dest = path(m, chain)
        if dest.exists():
            raise FileExistsError(dest)
        data = subprocess.check_output([args.binary, str(m), str(chain)])
        warm = ((384,768) if m==6 else (512,896))[chain%4>=2]
        expected = 1+warm//64+(192 if m==6 else 96)
        assert len(data.splitlines()) == expected
        temp = dest.with_suffix('.partial')
        temp.write_bytes(gzip.compress(data, compresslevel=6, mtime=0))
        temp.replace(dest)
        return f'm={m} chain={chain}'
    jobs = [(m,i) for i in range(12) for m in (12,6)]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for completed in pool.map(one,jobs):
            print(completed,flush=True)


if __name__ == '__main__':
    main()
