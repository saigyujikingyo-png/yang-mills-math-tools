"""Replay the original finite Wilson chains with a deterministic extra observer."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
ORIGINAL=HERE.parent.parent/'2026-12-03'/'z2-color-paths'
PIN='330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d'

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('destination',type=Path)
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--limit',type=int)
    parser.add_argument('--period',type=int,choices=(224,288),default=288)
    args=parser.parse_args()
    max_chains=32 if args.period==288 else 72
    frames=96 if args.period==288 else 64
    limit=args.limit if args.limit is not None else max_chains
    if not 1<=args.jobs<=64 or not 1<=limit<=max_chains:parser.error('invalid worker or chain count')
    dest=args.destination.resolve()
    dest.mkdir(parents=True,exist_ok=True)
    code=(ORIGINAL/'observe.cpp').read_bytes()
    assert sha256(code).hexdigest()==PIN
    header=dest/'z2-frozen-engine.hpp'
    body=code.split(b'int main(int argc,char** argv)')[0]
    if header.exists():assert header.read_bytes()==body
    else:header.write_bytes(body)
    exe=dest/f'rect-reader-{args.period}'
    source=HERE/('observer.cpp' if args.period==288 else 'reader224.cpp')
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
        '-I',str(dest),'-I',str(ORIGINAL),str(source),'-o',str(exe)],check=True)
    def one(pair):
        side,i=pair
        output=dest/(f'joint-{side}-{i}.bin' if args.period==288 else f'hold224-{i}.bin')
        params=[str(side),str(i)] if args.period==288 else [str(i),str(frames)]
        if output.exists():raise FileExistsError(output)
        partial=output.with_suffix('.part')
        with partial.open('xb') as h:
            subprocess.run([str(exe),*params],stdout=h,check=True)
        assert partial.stat().st_size==frames*args.period*5*3*8
        partial.rename(output)
        return side,i
    with ThreadPoolExecutor(args.jobs) as pool:
        for side,i in pool.map(one,[(side,i) for i in range(limit) for side in ((6,4) if args.period==288 else (4,))]):
            print('complete',side,i,flush=True)

if __name__=='__main__':main()
