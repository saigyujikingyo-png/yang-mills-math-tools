"""Full root replay and path comparisons from the public Wilson sources. Writes only temp files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import json
import subprocess as sp
from tempfile import TemporaryDirectory

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[3]
SCALAR=ROOT/'scalar'
DATA=SCALAR/'mixed_paired_fixed_anchor_probe_data'
DESIGN=[(r,k,4) for k in (1,16,256,1024) for r in range(24)]
DESIGN.extend((r,8192,1) for r in range(8))
DESIGN.extend((r,32768,1) for r in range(2))
HEADER=b'root,direction,K,branch,raw_log_ratio,odd_integrated_log_ratio,odd_log_loss,terminal\n'

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def hashes(d):
    old=json.loads((DATA/'data_sha256.json').read_text())
    rows={}
    for r in range(24):
        h=digest(d/f'a{r}')
        assert h==old[f'root{r:02d}.f64']
        assert (d/f'f{r}').stat().st_size==52*12**3*32
        rows[str(r)]=[h,digest(d/f'f{r}')]
    return rows

def compile_jobs(d):
    for name,dest,token in [
        ('mixed_paired_reflected_seams.cpp','ym_reflected_seams_core.hpp',b'\nint main(int argc,char** argv){'),
        ('mixed_paired_fixed_anchor_probe.cpp','ym_four_anchors.hpp',b'\nint main(int argc,char** argv) {')]:
        raw=(SCALAR/name).read_bytes()
        assert raw.count(token)==1
        (d/dest).write_bytes(raw.split(token)[0]+b'\n')
    for stem in ['roots','transport']:
        if stem=='transport':
            p=d/'ym_reflected_seams_core.hpp'
            raw=p.read_bytes()
            assert raw.count(b'class CirclePair {')==1
            p.write_bytes(raw.replace(b'class CirclePair {',b'class CirclePair {public:'))
        sp.run(['g++','-O3','-march=native','-std=c++17','-I',d,'-I',SCALAR,
                BASE/(stem+'.cpp'),'-o',d/stem],check=True)

def replay(jobs,maximum):
    selected=[v for v in DESIGN if v[1]<=maximum]
    assert selected and jobs>0
    with TemporaryDirectory(prefix='ym-arm-replay-') as td,ThreadPoolExecutor(max_workers=jobs) as pool:
        d=Path(td)
        compile_jobs(d)
        def outer(r):
            sp.run([d/'roots',str(r),d/f'a{r}',d/f'f{r}'],check=True)
        list(pool.map(outer,range(24)))
        assert hashes(d)==json.loads((BASE/'roots.json').read_text())
        print('24 four-slice and 24 full-state SHA256 matched',flush=True)
        import geometry
        geometry.verify(d)
        def inner(row):
            r,k,n=row
            return sp.check_output([d/'transport',str(r),d/f'f{r}',str(k),str(n)])
        selected.sort(key=lambda v:-v[1]*v[2])
        expected=(BASE/'paths.csv').read_bytes().splitlines(keepends=True)[1:]
        for row,out in zip(selected,pool.map(inner,selected)):
            r,k,n=row
            match=[line for line in expected if int(line.split(b',')[0])==r and int(line.split(b',')[2])==k]
            assert len(match)==n and out==b''.join(match),row
        print(sum(n for _,_,n in selected),'work and terminal rows byte-for-byte matched',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=4)
    p.add_argument('--maximum',type=int,default=32768)
    a=p.parse_args()
    replay(a.jobs,a.maximum)
