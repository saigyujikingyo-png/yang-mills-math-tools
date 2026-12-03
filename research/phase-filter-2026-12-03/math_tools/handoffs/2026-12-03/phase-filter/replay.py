"""Reconstruct the original 16 streams. Export only chain-averaged translation modes."""
import ast
import io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess as sp
import tempfile
import numpy as np

here=Path(__file__).resolve().parent
old=here.parent/'rank-arms'
chain=here.parent/'circle-pins'

def cpp():
    # Reuse the exact initialization and sweep schedule as data. No Python evaluation.
    nodes=ast.walk(ast.parse((old/'replay.py').read_text()))
    main,=[n.value for n in nodes if isinstance(n,ast.Constant)
           and isinstance(n.value,str) and 'int main(int argc' in n.value]
    prefix=(here.parent/'paired-seams/collar.cpp').read_text().replace(
        '../../../../slabs/heatbath.cpp',str(here.parents[3]/'slabs/heatbath.cpp'))
    probe=(chain/'probe.cpp').read_text()
    body=probe[probe.index('namespace circle'):probe.index('int main(')]
    rank=(old/'record.cpp').read_text()
    head='#include <fstream>\nstatic std::ofstream fields;\n'
    main=main.replace('int j=std::stoi', 'fields.open(argv[2],std::ios::binary); int j=std::stoi')
    rank=rank.replace('Stats stats(const Frame& f){','Stats stats(const Frame& f,bool save=false){')
    rank=rank.replace('auto a=stats(f),b=stats(g);','auto a=stats(f,true),b=stats(g,true);')
    rank=rank.replace('#include "local.inc"','#include "local.inc"\n'
                      '    if(save)for(auto &row:O)fields.write((const char*)row.data(),sizeof(double)*v);')
    return head+prefix+'\n'+body.replace('std::cout','std::cerr')+rank+main

def calc(jobs=2):
    oldrows=(chain/'frames.csv').read_bytes().splitlines(keepends=True)
    pairrows=(old/'pairs.csv').read_bytes().splitlines()
    locrows=(old/'local.csv').read_bytes().splitlines()
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)
        (p/'main.cpp').write_text(cpp())
        sp.run(['g++','-std=c++17','-ffp-contract=off','-O3','-I',old,p/'main.cpp','-o',p/'run'],check=True)
        def pair(j):
            file=p/f'{j}.bin'
            r=sp.run(['nice','-n','15',p/'run',str(j),file],capture_output=True,check=True)
            ref=b''.join(oldrows[i*96+t] for t in range(96) for i in (32+2*j,33+2*j))
            assert r.stderr==ref
            assert r.stdout.splitlines()==[pairrows[i]+b','+locrows[i] for i in range(96*j,96*j+96)]
            x=np.fromfile(file,dtype=np.float64).reshape(96,2,6,6,6,6) # frame,chain,t,z,y,x
            a=np.fft.fftn(x,axes=(3,4,5))/216
            rows=[]
            for h in range(4):
                f=(a.conj()*np.roll(a,-h,axis=2)).real.mean((0,2))
                target=(x*np.roll(x,-h,axis=2)).mean((0,2,3,4,5))
                assert np.max(abs(f.sum((1,2,3))-target))<1.e-14
                # Cross-check several translated observables in the original field coordinates.
                for z,y,b in ((0,0,1),(1,0,0),(1,3,5),(2,2,2)):
                    direct=(x*np.roll(x,(-h,-z,-y,-b),axis=(2,3,4,5))).mean((0,2,3,4,5))
                    mirror=(x*np.roll(x,(-h,z,y,b),axis=(2,3,4,5))).mean((0,2,3,4,5))
                    rec=np.fft.ifftn(f,axes=(1,2,3)).real[:,z,y,b]*216
                    assert np.max(abs(rec-(direct+mirror)/2))<2.e-14
                rows.append(f.reshape(2,216))
            return np.stack(rows,axis=-1)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            mat=np.concatenate(list(pool.map(pair,range(8))))
    out=io.StringIO()
    np.savetxt(out,mat.reshape(-1,4),fmt='%.14e',delimiter=',')
    return out.getvalue().encode('ascii')

if __name__=='__main__':
    import argparse,sys
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--emit',action='store_true')
    a=p.parse_args()
    data=calc(a.jobs)
    if a.emit:sys.stdout.buffer.write(data)
    else:
        assert data==(here/'modes.csv').read_bytes()
        print('16 archived chains, 1536 frames and 216 translation modes per chain OK')
