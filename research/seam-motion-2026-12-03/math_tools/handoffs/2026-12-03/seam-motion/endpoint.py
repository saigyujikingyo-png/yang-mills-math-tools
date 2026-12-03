"""Same-snapshot orbit scores, using the public m6 coefficients. No fitting."""
import json, sys, hashlib, subprocess as sp, tempfile
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[3]
sys.path.insert(0,str(here.parent/'axis-orbit'))
from orbit import features, scores

def run():
    src=(root/'scalar/mixed_paired_spatial_information_probe.cpp').read_text().split('void run(int m,int c,bool bench)')[0]
    src+=r'''
}
#include <fstream>
int main(int argc,char** argv){
    spatial_info::Features geometry(6);
    for(int j=1;j<argc;++j){
        std::ifstream input(argv[j],std::ios::binary);
        if(!input)return 1;
        std::vector<Q> a(4*6*1728);
        for(auto& q:a){
            std::array<float,4> u{};
            input.read(reinterpret_cast<char*>(u.data()),16);
            q=normalized(Q{u[0],u[1],u[2],u[3]});
        }
        if(!input || input.peek()!=EOF)return 2;
        for(int t:{0,3}){
            auto values=geometry.snapshot(a,t);
            for(double v:values) {
                float f=static_cast<float>(v);
                std::cout.write(reinterpret_cast<const char*>(&f),4);
            }
        }
    }
}
'''
    keys=[(i,t) for i in range(8) for t in (16,48)]
    paths=[root/f'scalar/mixed_paired_cover_probe_data/chain{i}_draw{t}.f32' for i,t in keys]
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        (d/'s.cpp').write_text(src)
        sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',str(root/'scalar'),str(d/'s.cpp'),'-o',str(d/'s')],check=True)
        b=sp.check_output([str(d/'s'),*map(str,paths)])
    a=np.frombuffer(b,dtype='<f4').reshape(16,2,1083)
    cfg=json.loads((here.parent/'axis-orbit/m6.json').read_text())['config']
    x=features(a)
    z=scores(x,cfg)
    assert z.shape==(16,216)
    for move in [(1,0,4),(2,3,1),(5,5,5)]:
        t=x.copy()
        t[:,1]=np.roll(t[:,1],tuple(-v for v in move),axis=(1,2,3))
        assert abs(scores(t,cfg)[:,0]-z[:,np.ravel_multi_index(move,(6,6,6))]).max()<1e-11
    d=-np.expm1((z-z[:,:1])/2).mean(axis=1)
    out=dict(sha256=hashlib.sha256(b).hexdigest(),m=6,beta=cfg['beta'],first=0,second=3,
             snapshots={f'{i}-{t}':round(float(v),12) for (i,t),v in zip(keys,d)})
    print(json.dumps(out,indent=2))
if __name__=='__main__':run()
