"""Replay all five lengths of the original ordinary 6^3 circles, in a temporary directory."""
from pathlib import Path
import tempfile
import subprocess as sp
import sys
from concurrent.futures import ThreadPoolExecutor
import argparse
here=Path(__file__).resolve().parent
old=here.parent/'circle-pins'
def replay(jobs=2,event=False):
    orig=(old/'probe.cpp').read_text()
    orig=orig.replace('../../../../slabs/heatbath.cpp',str(here.parents[3]/'slabs/heatbath.cpp'))
    place='}\n}\nint main('
    assert orig.count(place)==1
    src=orig.replace(place,'    #include "capture.inc"\n'+place)
    if event:src=src.replace('capture.inc','event.inc')
    src=src.replace('std::cout<<std::setprecision(17);','std::cout<<std::setprecision(17);std::cerr<<std::setprecision(17);')
    frames=(old/'frames.csv').read_bytes().splitlines(keepends=True)
    assert len(frames)==5*16*96
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        (tmp/'main.cpp').write_text(src)
        exe=tmp/'probe'
        sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',here,tmp/'main.cpp','-o',exe],check=True)
        def one(j):
            L,i=4+j//16,j%16
            result=sp.run(['nice','-n','15',exe,str(L),str(i)],check=True,capture_output=True)
            assert result.stdout==b''.join(frames[96*j:96*(j+1)]),(L,i)
            rows=result.stderr.splitlines(keepends=True)
            assert len(rows)==96*(2 if event else L//2-1)
            return b''.join(str(i).encode()+b','+r for r in rows)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            return b''.join(pool.map(one,range(32,48) if event else range(80)))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    ap.add_argument('--emit',action='store_true')
    args=ap.parse_args()
    data=replay(args.jobs)
    if args.emit:sys.stdout.buffer.write(data)
    else:
        assert data==(here/'circles.csv').read_bytes()
        print('Five lengths, 80 archived chains and all 7680 original frames matched')
