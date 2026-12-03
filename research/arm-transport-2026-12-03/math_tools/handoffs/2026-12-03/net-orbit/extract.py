"""Rebuild the endpoint features and exact first two SU(2) conditional moments."""
from pathlib import Path
import sys, tempfile, subprocess, hashlib, json
import numpy as np
from scipy.special import ive
base=Path(__file__).resolve().parent
scalar=base.parents[3]/'scalar'
sys.path.insert(0,str(scalar))
cpp=r"""
#include <fstream>
int main(int argc,char**argv){
    spatial_info::Features stage(6);
    for(int j=1;j<argc;++j){
        std::ifstream in(argv[j],std::ios::binary);
        for(int i=0;i<4;++i){
            spatial_info::Field a(3*1728);
            in.read(reinterpret_cast<char*>(a.data()),a.size()*sizeof(Q));
            if(!in) return 2;
            for(double x:stage.slice(a)){
                float y=x;
                std::cout.write(reinterpret_cast<char*>(&y),sizeof y);
            }
        }
        if (in.peek()!=EOF) return 3;
    }
}
"""
def moments(h):
    r=np.linalg.norm(h,axis=-1)
    b=np.full_like(r,.25)
    nz=r>1.e-5
    b[nz]=ive(2,r[nz])/ive(1,r[nz])/r[nz]
    b[~nz]-=r[~nz]**2/96
    m=(b[...,None]*h).mean(axis=-2)
    e=h/np.where(r>0,r,1)[...,None]
    k=b.mean(axis=-1)[...,None,None]*np.eye(4)+np.einsum('...ti,...tj,...t->...ij',e,e,1-4*b)/h.shape[-2]
    assert abs(np.trace(k,axis1=-2,axis2=-1)-1).max()<1e-12
    assert np.linalg.eigvalsh(k-m[...,None]*m[...,None,:]).min()>-1e-12
    return m,k
def extract():
    import mixed_paired_spatial_coupled_probe as arch
    import mixed_paired_spatial_resumed_discrimination as old
    spec=json.loads((scalar/'mixed_paired_spatial_resumed_discrimination.json').read_text())
    for name,digest in spec['raw_hash_by_old_extra_coupled_folder'].items():
        assert old.aggregate_hash(scalar/name)==digest
    files=[arch.ANCHORS/('root%02d.f64'%i) for i in range(24)]
    tab=json.loads((arch.ANCHORS/'data_sha256.json').read_text())
    assert all(hashlib.sha256(x.read_bytes()).hexdigest()==tab[x.name] for x in files)
    with tempfile.TemporaryDirectory() as td:
        src=(scalar/'mixed_paired_spatial_information_probe.cpp').read_text()
        path=Path(td)/'main.cpp'
        path.write_text(src[:src.rindex('int main(')]+cpp)
        exe=path.with_suffix('')
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',str(scalar),str(path),'-o',str(exe)],check=True)
        feat=np.frombuffer(subprocess.check_output([exe,*files]),'<f4').reshape(48,2,1083)
    rows=[]
    for i in range(24):
        rank,new,orig,_=arch.read(i)
        assert rank==spec['roots'][i]['rank']
        rows.append(moments(np.concatenate([orig,new],axis=2)))
    return dict(features=feat,mean=np.stack([x[0] for x in rows]),second=np.stack([x[1] for x in rows]))
if __name__=='__main__':
    data=extract()
    file=base/'roots.npz'
    if '--write' in sys.argv:np.savez_compressed(file,**data)
    with np.load(file) as saved:
        for k,v in data.items():np.testing.assert_allclose(saved[k],v,rtol=0,atol=2e-13)
    print('24 anchors and 72 bank archives verified')
