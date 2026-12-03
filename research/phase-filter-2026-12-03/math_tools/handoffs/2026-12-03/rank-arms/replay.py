"""Only the archived 6^3 by 6 chains. Reject differences in any original column."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess as sp
import tempfile
import sys
from hashlib import sha256
here=Path(__file__).resolve().parent
old=here.parent/'circle-pins'
def run(jobs):
    prefix=(here.parent/'paired-seams'/'collar.cpp').read_text().replace(
        '../../../../slabs/heatbath.cpp',str(here.parents[3]/'slabs/heatbath.cpp'))
    origin=(old/'probe.cpp').read_text()
    body=origin[origin.index('namespace circle'):origin.index('int main(')]
    src=prefix+'\n'+body.replace('std::cout','std::cerr')+(here/'record.cpp').read_text()+r"""
int main(int argc,char** argv){
    int j=std::stoi(argv[1]);
    int n=6,a=2*j,b=2*j+1;
    Random ra(9830219485237ULL+100019ULL*n+971ULL*a);
    Random rb(9830219485237ULL+100019ULL*n+971ULL*b);
    Slab A(6,n,0.,ra,a%2,true),B(6,n,0.,rb,b%2,true);
    for(int u=0;u<512;u++)A.sweep(cut::beta,ra);
    for(int u=0;u<768;u++)B.sweep(cut::beta,rb);
    std::cout<<std::setprecision(17);
    std::cerr<<std::setprecision(17);
    for(int t=0;t<96;t++){
        for(int u=0;u<3;u++){A.sweep(cut::beta,ra);B.sweep(cut::beta,rb);}
        circle::record(A,n);
        circle::record(B,n);
        ranks::record(A.snapshot(),B.snapshot(),j,t);
    }
}
"""
    original=(old/'frames.csv').read_bytes().splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        exe=root/'rank'
        (root/'main.cpp').write_text(src)
        sp.run(['g++','-std=c++17','-ffp-contract=off','-O3','-I',here,root/'main.cpp','-o',exe],check=True)
        def pair(j):
            ids=[32+2*j,33+2*j]
            ref=b''.join(original[i*96+t] for t in range(96) for i in ids)
            r=sp.run(['nice','-n','15',exe,str(j)],capture_output=True,check=True)
            if r.stderr!=ref:raise ValueError(('changed old trajectory',j))
            if len(r.stdout.splitlines())!=96:raise ValueError(('shape',j))
            return r.stdout
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            raw=b''.join(pool.map(pair,range(8))).splitlines()
            v=[z.split(b',') for z in raw]
            assert all(len(z)==75 for z in v)
            return tuple(b''.join(b','.join(z[part])+b'\n' for z in v)
                         for part in (slice(55),slice(55,None)))
if __name__=='__main__':
    b,l=run(2)
    assert b==(here/'pairs.csv').read_bytes()
    if sys.argv[1:]==['--local']:sys.stdout.buffer.write(l)
    else:
        assert l==(here/'local.csv').read_bytes()
        print('16 streams, 6144 center settings and local moments matched',sha256(l).hexdigest())
