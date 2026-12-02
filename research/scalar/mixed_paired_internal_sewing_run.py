"""Generate independent positive Wilson ladders for the ordinary-circle/open-arc ratio."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time


DATA = Path(os.environ.get('YM_INTERNAL_SEWING_DATA', Path(__file__).with_name('mixed_paired_internal_sewing_data')))


def path(segment, chain):
    return DATA/f's{segment}_c{chain}.csv.gz'


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('binary')
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--chains',type=int,nargs='+',default=list(range(8)))
    args=parser.parse_args()
    if not 1<=args.workers<=8 or len(set(args.chains))!=len(args.chains) or any(i not in range(8) for i in args.chains):
        parser.error('invalid worker count or chain list')
    DATA.mkdir(exist_ok=True)
    def one(job):
        segment,chain=job
        file=path(segment,chain)
        if file.exists():raise FileExistsError(file)
        raw=subprocess.check_output([args.binary,str(segment),str(chain)])
        rows=raw.splitlines()
        if len(rows)!=128*13+2 or not rows[-1].startswith(b'# swaps '):raise ValueError('incomplete ladder')
        temp=file.with_suffix('.partial')
        temp.write_bytes(gzip.compress(raw,compresslevel=5,mtime=0))
        temp.replace(file)
        return job
    jobs=[(s,c) for c in args.chains for s in (3,4,0,7,2,5,1,6)]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(one,job) for job in jobs]
        for i,future in enumerate(as_completed(futures),1):
            print(i,'of',len(jobs),future.result(),'seconds',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':main()
