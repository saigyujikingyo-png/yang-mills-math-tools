"""Replay the public 16 chains, check each old column, add two second moments."""
import argparse,subprocess as sp,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
base=Path(__file__).resolve().parent
old=base.parent/'pressure-tail'
def replace(s,key,value):
    assert s.count(key)==1
    return s.replace(key,value)
def source():
    src=(old/'probe.cpp').read_text()
    src=replace(src,'#include "../../../../slabs/heatbath.cpp"',(base.parents[3]/'slabs/heatbath.cpp').read_text())
    src=replace(src,'double orbit=0, direct=0;','double orbit=0, direct=0, diag=0, proj=0;')
    src=replace(src,'direct+=f0/18.;',"""direct+=f0/18.;
            diag+=f0*f0/18.;
            proj+=(std::norm(p)+std::norm(q))/36.;""")
    return replace(src,"<<direct<<','<<orbit<<","<<direct<<','<<orbit<<','<<diag<<','<<proj<<")
def replay(jobs):
    raw=(old/'frames.csv').read_bytes().splitlines()
    assert len(raw)==1536
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)
        (path/'more.cpp').write_text(source())
        sp.run(['g++','-O3','-ffp-contract=off','-std=c++17',str(path/'more.cpp'),'-o',str(path/'more')],check=True)
        def one(i):
            data=sp.check_output(['nice','-n','15',str(path/'more'),str(i)]).splitlines()
            assert len(data)==96
            extra=[]
            for j,line in enumerate(data):
                head,a,b=line.rsplit(b',',2)
                assert head==raw[96*i+j],(i,j)
                assert 0<=float(a)<=1 and 0<=float(b)<=.50000000000001
                extra.append(a+b','+b+b'\n')
            return b''.join(extra)
        with ThreadPoolExecutor(max(1,min(jobs,4))) as pool:
            for block in pool.map(one,range(16)):
                sys.stdout.buffer.write(block);sys.stdout.buffer.flush()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=2)
    replay(p.parse_args().jobs)
