"""Replay the pinned six-cube experiment in a fresh directory, verifying the source field."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
from pathlib import Path
import subprocess
import time

import numpy as np

HERE=Path(__file__).resolve().parent
PREVIOUS=HERE.parent/'physical37-measure'
SOURCES={
    PREVIOUS/'branch.cpp':'ccaac1678c75cbb4f94a95addc35e2a755af4db560b057ab084cd9861896f970',
    PREVIOUS/'magnetic.cpp':'3a183fec56d0b79ffd22eb14a5d9755ba4625e501ce0a489a675b8f75ccd5d4d',
    HERE.parent/'joint-rectangle/observer.cpp':'9a919b7162ffbed64ea0a51c6341585090f1a2324432eaaed955353a0d7e32c3',
}

def replace_once(src,old,new):
    if src.count(old)!=1:raise ValueError('pinned specialization missing '+old)
    return src.replace(old,new)

def build(work):
    spec=importlib.util.spec_from_file_location('rest_replay',HERE.parent/'rest-pair/replay.py')
    old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    for path,digest in {**old.SOURCES,**SOURCES}.items():
        if sha256(path.read_bytes()).hexdigest()!=digest:raise ValueError('frozen source changed '+str(path))
    raw=(old.DAY/'z2-color-paths/observe.cpp').read_bytes()
    engine,marker,_=raw.partition(b'int main(int argc,char** argv)')
    if not marker:raise ValueError('missing frozen Wilson header')
    (work/'z2-frozen-engine.hpp').write_bytes(b'#pragma once\n'+engine)
    # Only the cube length, the corresponding active-edge count, independent
    # seed pair and the additional six-cube fixture differ from the prior reader.
    core=replace_once((PREVIOUS/'branch.cpp').read_text(),'constexpr int l=4,','constexpr int l=6,')
    core=replace_once(core,'edges.size()!=1296','edges.size()!=21*vol-3*area')
    (work/'branch.cpp').write_text(core)
    main=replace_once((PREVIOUS/'magnetic.cpp').read_text(),
        'parent_stream=652904731087361ULL,inner_stream=831675042918317ULL',
        'parent_stream=594872150326491ULL,inner_stream=718305462971833ULL')
    main=replace_once(main,'{magnetic_fixture();return 0;}',
                           '{branch37::fixture();magnetic_fixture();return 0;}')
    (work/'six.cpp').write_text(main)
    core,marker,_=main.rpartition('\nint main(int argc,char** argv) {')
    if not marker:raise ValueError('missing six-cube simulation entry')
    (work/'six-lib.hpp').write_text(core+'\n')
    exe=work/'six'
    flags=['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize',
           '-I',str(work),'-I',str(PREVIOUS),'-I',str(old.DAY/'z2-color-paths')]
    subprocess.run([*flags,str(work/'six.cpp'),'-o',str(exe)],check=True)
    subprocess.run([*flags,str(HERE/'field_check.cpp'),'-o',str(work/'signed-check')],check=True)
    return exe

def audit(exe):
    values=np.fromstring(subprocess.check_output([str(exe),'--fixture']).decode(),sep=' ').reshape(2,5)
    old=HERE.parent/'innovation36-measure'
    with np.load(old/'frames.npz',allow_pickle=False) as d:r=d['frames'][1,0,0]
    with np.load(old/'integrated.npz',allow_pickle=False) as d:s=d['frames'][1,0,0]
    expected=np.array([[*r[23:25],r[12],r[3],s[4]],[*r[23:25],r[12],r[3],r[0]]])
    np.testing.assert_array_equal(values[:,:2],expected[:,:2]);
    np.testing.assert_allclose(values[:,2:],expected[:,2:],rtol=0,atol=4e-13)
    diagnostic=np.fromstring(subprocess.check_output([str(exe.parent/'signed-check')]).decode(),sep=' ')
    ref=np.r_[r[23:25],r[:6],r[12:14],r[14:23],s[3:5]]
    np.testing.assert_array_equal(diagnostic[:2],ref[:2]);
    np.testing.assert_allclose(diagnostic[2:],ref[2:],rtol=0,atol=4e-13)
    print('six-cube archived fingerprint',values[0,:2],
          'maximum absolute errors',np.abs(values-expected).max(axis=1),
          'signed Gram, raw time and integrated distances',np.max(np.abs(diagnostic-ref)),flush=True)

def run(work,jobs,save,fixture_only):
    work.mkdir(exist_ok=False,parents=True);exe=build(work);audit(exe)
    if fixture_only:return
    start=time.monotonic()
    def one(i):
        data=subprocess.check_output([str(exe),str(i),'32']);rows=np.frombuffer(data,dtype='<f8').reshape(32,27)
        if not np.isfinite(rows).all():raise ValueError('nonfinite chain '+str(i))
        (work/f'chain-{i:02d}.bin').write_bytes(data)
        print('chain',i,'completed after',round(time.monotonic()-start,1),'seconds',flush=True)
        return rows
    with ThreadPoolExecutor(max_workers=jobs) as pool:out=np.array(list(pool.map(one,range(32))))
    np.testing.assert_array_equal(out[:,:,-3],16*12*8)
    if len(np.unique(out[:,:,-2:].reshape(-1,2),axis=0))!=1024:raise ValueError('repeated field fingerprint')
    if save is None:
        with np.load(HERE/'frames.npz',allow_pickle=False) as d:np.testing.assert_array_equal(out,d['frames'])
    else:
        with save.open('xb') as f:np.savez_compressed(f,frames=out)
    print('frame SHA-256',sha256(out.tobytes()).hexdigest(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('fresh_directory',type=Path)
    p.add_argument('--jobs',type=int,default=8);p.add_argument('--save',type=Path);p.add_argument('--fixture-only',action='store_true')
    a=p.parse_args();run(a.fresh_directory.resolve(),a.jobs,a.save,a.fixture_only)
