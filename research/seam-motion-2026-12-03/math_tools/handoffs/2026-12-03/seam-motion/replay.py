"""Replay fixed forked proposals on the archived fields. No outer-chain transitions."""
from pathlib import Path
import argparse, os, subprocess as sp, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
root=here.parents[3]
data=root/'scalar/mixed_paired_cover_probe_data'
header='pair,draw,sign,n,fork,replica,direction,seed,raw,aligned,work,error\n'
def build(d):
    src=(root/'scalar/mixed_paired_seam_alignment.cpp').read_text()
    slab=(root/'slabs/heatbath.cpp').read_text()
    assert slab.count('class Slab {')==1
    # Expose the geometry only in the private compilation unit.
    src=src[:src.rindex('int main(')].replace('#include "../slabs/heatbath.cpp"',slab.replace('class Slab {','class Slab {\npublic:'))
    (d/'combined.cpp').write_text(src+'\n'+(here/'motion.cpp').read_text())
    sp.run(['g++','-std=c++17','-ffp-contract=off','-O3',str(d/'combined.cpp'),'-o',str(d/'motion')],check=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--short',action='store_true')
    p.add_argument('--mixed',action='store_true')
    p.add_argument('--long',action='store_true',help='two exploratory roots only')
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        build(d)
        def run(row):
            b=sp.check_output([str(d/'motion'),str(data),*map(str,row)],text=True)
            assert len(b.splitlines())==(4 if row[2]==1 else 16)
            return b
        print(header,end='',flush=True)
        steps=([-8] if a.short else [-8,-256,-1024]) if a.mixed else ([1,8] if a.short else [1,8,64,256])
        rows=[(i,t,n) for n in steps for i in range(4 if n!=-1024 else 1) for t in (16,48)]
        if a.long: rows=[(i,16,-4096) for i in (0,1)]
        with ThreadPoolExecutor(max_workers=max(1,min(a.jobs,4))) as pool:
            for b in pool.map(run,rows):print(b,end='',flush=True)
if __name__=='__main__':main()
