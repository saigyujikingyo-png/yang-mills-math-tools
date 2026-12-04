"""Replay independent Wilson branches in a fresh directory, or compare to the frame archive."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
from pathlib import Path
import subprocess
import time

import numpy as np

HERE=Path(__file__).resolve().parent
PREVIOUS=HERE.parent/'innovation36-measure'

def build(work,magnetic):
    spec=importlib.util.spec_from_file_location('rest_replay',HERE.parent/'rest-pair/replay.py')
    source=importlib.util.module_from_spec(spec);spec.loader.exec_module(source)
    for path,digest in source.SOURCES.items():
        if sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError('upstream Wilson implementation changed: '+str(path))
    observer=HERE.parent/'joint-rectangle/observer.cpp'
    if sha256(observer.read_bytes()).hexdigest()!='9a919b7162ffbed64ea0a51c6341585090f1a2324432eaaed955353a0d7e32c3':
        raise ValueError('six-edge observer changed')
    raw=(source.DAY/'z2-color-paths/observe.cpp').read_bytes()
    head,marker,_=raw.partition(b'int main(int argc,char** argv)')
    if not marker:raise ValueError('frozen Wilson header is missing')
    (work/'z2-frozen-engine.hpp').write_bytes(b'#pragma once\n'+head)
    mode='magnetic' if magnetic else 'branch'
    exe=work/mode
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
                    '-I',str(work),'-I',str(source.DAY/'z2-color-paths'),str(HERE/(mode+'.cpp')),
                    '-o',str(exe)],check=True)
    return exe

def audit(exe,magnetic):
    actual=np.fromstring(subprocess.check_output([str(exe),'--fixture']).decode(),sep=' ')
    with np.load(PREVIOUS/'frames.npz',allow_pickle=False) as f:
        row=f['frames'][0,0,0]
    with np.load(PREVIOUS/'integrated.npz',allow_pickle=False) as f:
        expected6=f['frames'][0,0,0,4]
    expected=[*row[23:25],row[12],row[3],row[0] if magnetic else expected6]
    np.testing.assert_array_equal(actual[:2],expected[:2]);
    np.testing.assert_allclose(actual[2:],expected[2:],rtol=0,atol=4e-13)
    print('original-field fingerprint and endpoint norms',actual,
          'largest absolute difference',np.max(np.abs(actual-np.array(expected))),flush=True)

def run(work,jobs,save,fixture_only,magnetic):
    work.mkdir(exist_ok=False,parents=True)
    exe=build(work,magnetic)
    audit(exe,magnetic)
    if fixture_only:return
    started=time.monotonic()
    def one(i):
        output=subprocess.check_output([str(exe),str(i),'32'])
        matrix=np.frombuffer(output,dtype='<f8').reshape(32,27 if magnetic else 22)
        if not np.isfinite(matrix).all():raise ValueError('nonfinite output from chain '+str(i))
        (work/f'chain-{i:02}.bin').write_bytes(output)
        print('chain',i,'completed after',round(time.monotonic()-started,1),'seconds',flush=True)
        return matrix
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows=np.array(list(pool.map(one,range(32))))
    np.testing.assert_array_equal(rows[:,:,-3],16*12*8)
    if np.unique(rows[:,:,-2:].reshape(-1,2),axis=0).shape[0]!=1024:
        raise ValueError('independent outer fields have repeated fingerprints')
    if save is None:
        with np.load(HERE/('magnetic.npz' if magnetic else 'frames.npz'),allow_pickle=False) as f:
            np.testing.assert_array_equal(rows,f['frames'])
    else:
        with save.open('xb') as f:np.savez_compressed(f,frames=rows)
    print('frame SHA-256',sha256(rows.tobytes()).hexdigest(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fresh_directory',type=Path);p.add_argument('--jobs',type=int,default=8)
    p.add_argument('--save',type=Path);p.add_argument('--fixture-only',action='store_true')
    p.add_argument('--magnetic',action='store_true')
    a=p.parse_args();run(a.fresh_directory.resolve(),a.jobs,a.save,a.fixture_only,a.magnetic)
