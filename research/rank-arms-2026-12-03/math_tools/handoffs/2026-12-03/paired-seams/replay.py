"""Replay the existing Wilson seeds and check the entire original output first."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess as sp
import tempfile
import sys
from hashlib import sha256
here=Path(__file__).resolve().parent
old=here.parent/'circle-pins'
def run(jobs):
    prefix=(here/'collar.cpp').read_text().replace(
        '../../../../slabs/heatbath.cpp',str(here.parents[3]/'slabs/heatbath.cpp'))
    origin=(old/'probe.cpp').read_text()
    body=origin[origin.index('namespace circle'):origin.index('int main(')]
    src=prefix+'\n'+body.replace('std::cout','std::cerr')+r"""
int main(int argc,char** argv){
    int j=std::stoi(argv[1]);
    int n=j<16?4:6,m=j<16?8:6;
    int a=j<16?j:2*(j-16),b=j<16?j:2*(j-16)+1;
    Random ra(9830219485237ULL+100019ULL*n+971ULL*a);
    Random rb(9830219485237ULL+100019ULL*m+971ULL*b);
    Slab A(6,n,0.,ra,a%2,true),B(6,m,0.,rb,b%2,true);
    for(int u=0;u<(a%2?768:512);u++)A.sweep(cut::beta,ra);
    for(int u=0;u<(b%2?768:512);u++)B.sweep(cut::beta,rb);
    std::cout<<std::setprecision(17);
    std::cerr<<std::setprecision(17);
    for(int t=0;t<96;t++){
        for(int u=0;u<3;u++)A.sweep(cut::beta,ra);
        for(int u=0;u<3;u++)B.sweep(cut::beta,rb);
        circle::record(A,n);
        circle::record(B,m);
        cut::record(A.snapshot(),n,B.snapshot(),m,j);
    }
}
"""
    original=(old/'frames.csv').read_bytes().splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        exe=root/'collars'
        (root/'main.cpp').write_text(src)
        sp.run(['g++','-std=c++17','-ffp-contract=off','-O3',root/'main.cpp','-o',exe],check=True)
        def pair(j):
            ids=[j,64+j] if j<16 else [2*(j-16)+32,2*(j-16)+33]
            ref=b''.join(original[i*96+t] for t in range(96) for i in ids)
            r=sp.run(['nice','-n','15',exe,str(j)],capture_output=True,check=True)
            if r.stderr!=ref:raise ValueError(('changed old trajectory',j))
            if len(r.stdout.splitlines())!=96:raise ValueError(('shape',j))
            return r.stdout
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            return b''.join(pool.map(pair,range(24)))
if __name__=='__main__':
    b=run(2)
    if sys.argv[1:]==['--stdout']:sys.stdout.buffer.write(b)
    else:
        assert b==(here/'seams.csv').read_bytes()
        print('verified 48 source streams and 2304 paired frames',sha256(b).hexdigest())
