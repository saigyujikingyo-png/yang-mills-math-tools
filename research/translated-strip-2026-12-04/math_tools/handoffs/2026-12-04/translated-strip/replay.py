"""Rebuild the preregistered reflected strip ensemble from its seeds."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import numpy as np

HERE = Path(__file__).resolve().parent
def replay(generate=False, jobs=8, chain=None):
    contract=(HERE/'design.json').read_bytes()
    assert sha256(contract).hexdigest()=='43ebdeefddd3fc3ae51e59cf701b185caa486914be03c66add0d67d70a808961'
    cfg=json.loads(contract)['sampling']
    engine=HERE.parent/'signed47'/'wilson-inputs.zip'
    assert sha256(engine.read_bytes()).hexdigest()=='fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339'
    with TemporaryDirectory(prefix='translated-strip-') as d:
        work=Path(d)
        with ZipFile(engine) as arch:
            for name in ('scalar/mixed_paired_free_arc_boundary.cpp','slabs/heatbath.cpp','field.hpp'):
                p=work/name
                p.parent.mkdir(exist_ok=True,parents=True)
                p.write_bytes(arch.read(name))
        exe=work/'observe'
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
                        '-I',str(work),str(HERE/'observe.cpp'),'-o',exe],check=True)
        subprocess.run([exe,'--geometry'],check=True)
        chosen=list(range(cfg['chains'])) if chain is None else [chain]
        def one(ch):
            values=(ch,cfg['frames'],cfg['warm'],cfg['stride'],cfg['seed'])
            data=subprocess.check_output([str(exe),*map(str,values)])
            return np.frombuffer(data,dtype=np.float64).reshape(cfg['frames'],52)
        with ThreadPoolExecutor(jobs) as pool:
            data=np.stack(list(pool.map(one,chosen)))
    path=HERE/'frames.npz'
    if generate:
        assert chain is None
        with path.open('xb') as stream:
            np.savez_compressed(stream,frames=data)
    else:
        with np.load(path,allow_pickle=False) as arch:
            np.testing.assert_array_equal(arch['frames'][chosen],data)
    print(data.shape,sha256(data.tobytes()).hexdigest(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--generate',action='store_true')
    p.add_argument('--jobs',type=int,choices=range(1,25),default=8)
    p.add_argument('--chain',type=int,choices=range(24))
    args=p.parse_args()
    replay(args.generate,args.jobs,args.chain)
