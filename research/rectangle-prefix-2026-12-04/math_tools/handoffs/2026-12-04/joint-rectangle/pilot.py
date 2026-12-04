"""Apply the already frozen six-edge observer to the separate seed33 pilot."""
import argparse
import json
import subprocess
import tempfile
from hashlib import sha256
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from replay import HERE, ORIGINAL, PIN
from extract import moments
from analysis import diagnostic

HERE33=HERE.parent/'lag33-measure'
def replay(path,jobs):
    design=json.loads((HERE33/'design.json').read_text())
    assert (design['warmup_sweeps'],design['stride_sweeps'],design['frames'],design['chains'])==(320,5,12,8)
    code=(ORIGINAL/'observe.cpp').read_bytes()
    assert sha256(code).hexdigest()==PIN
    (path/'z2-frozen-engine.hpp').write_bytes(code.split(b'int main(int argc,char** argv)')[0])
    exe=path/'pilot-reader'
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
                    '-I',str(path),'-I',str(ORIGINAL),str(HERE/'reader-pilot.cpp'),'-o',str(exe)],check=True)
    upstream=np.load(HERE33/'pilot.npz',allow_pickle=False)['frames']
    def one(key):
        k,i=key
        side=design['sides'][k]
        data=subprocess.check_output([str(exe),str(side),str(i),str(design['outer_seed_base'])])
        raw=np.frombuffer(data,dtype='<f8').reshape(12,288,5,3)
        vals=[moments(x[None])[0] for x in raw]
        olds=np.array([v['raw'] for v in vals])
        error=np.max(np.abs(olds-upstream[k,i,:,0]))
        assert error<1e-13,error
        return dict(chain=i,sha256=sha256(data).hexdigest(),anchor_error=float(error),
                    six17=np.mean([v['six17'] for v in vals],0).tolist())
    with ThreadPoolExecutor(jobs) as pool:
        entries=list(pool.map(one,[(k,i) for k in range(2) for i in range(8)]))
    return [entries[:8],entries[8:]]

def audit(batches):
    upstream=np.load(HERE33/'pilot.npz',allow_pickle=False)['frames']
    out=[]
    for k,group in enumerate(batches):
        mats=np.array([r['six17'] for r in group])
        h=mats[:,3,1]-mats[:,5,1]
        stats=diagnostic(mats)
        other=(upstream[k,:,:,3,3,1]-upstream[k,:,:,3,5,1]).mean(1)
        out.append(dict(side=(4,6)[k],chains=len(group),signed_h3=stats['h3'],pivot=stats['pivot'],
                        full_cost=stats['cost'],determinant=stats['determinant'],
                        signed_h3_cut16_covariance=(np.cov(h,other,ddof=1)/len(group)).tolist(),
                        raw_anchors=8*12*7*3,max_anchor_error=max(r['anchor_error'] for r in group)))
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--replay',action='store_true')
    p.add_argument('--jobs',type=int,default=4)
    opt=p.parse_args()
    if opt.replay:
        with tempfile.TemporaryDirectory() as d:chains=replay(Path(d),opt.jobs)
    else:chains=json.loads((HERE/'pilot33.json').read_text())['batches']
    print(json.dumps(dict(batches=chains,results=audit(chains)),indent=2,allow_nan=False))
