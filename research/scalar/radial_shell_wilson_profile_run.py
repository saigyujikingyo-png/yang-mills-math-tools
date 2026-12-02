"""Stream ordinary Wilson fields into sufficient Fourier moments and selected full marks."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import os
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.fft import fftn

DATA=Path(os.environ.get('YM_RADIAL_SHELL_DIR',Path(__file__).with_name('radial_shell_wilson_profile_data')))
CENTER=.1


def orbit_table(n):
    k=np.rint(np.fft.fftfreq(n)*n).astype(int);vec=np.stack(np.meshgrid(k,k,k,k,indexing='ij'),axis=-1).reshape(-1,4)
    shapes,orb=np.unique(np.sort(abs(vec),axis=-1),axis=0,return_inverse=True)
    return shapes,orb,vec


def reduce_field(raw,orb):
    v=raw.astype(np.float64)-CENTER;n=raw.shape[-1];volume=n**4
    modes=fftn(v,axes=(-4,-3,-2,-1),workers=1)/volume
    powers=(modes*modes.conj()).real.mean(axis=0).reshape(3,-1)
    reduced=np.stack([np.bincount(orb,weights=h) for h in powers])
    means=v.mean(axis=(0,2,3,4,5));plane=v.mean(axis=(-3,-2,-1))
    assert np.max(abs(reduced.sum(axis=1)-(v*v).mean(axis=(0,2,3,4,5))))<2e-13
    return means,reduced,plane


def job(binary,L,c,bench=False):
    n=12 if L==24 else L;octets=2 if L==24 else 1;records=2 if bench else (128 if L==24 else 192)
    path=DATA/f'L{L}_chain{c:02d}.npz'
    if path.exists() and not bench:raise FileExistsError(path)
    shapes,orb,_=orbit_table(n)
    cmd=[str(binary),'bench' if bench else 'run',str(L),str(c)];start=time.monotonic()
    header=[];means=[];powers=[];planes=[];images={}
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE) as proc:
        for draw in range(records):
            a=np.frombuffer(proc.stdout.read(36),dtype='<f4').astype(int);assert len(a)==9 and a[0]==draw and a[1]==a[5]
            assert np.all((a[1:]>=0)&(a[1:]<octets));header.append(a)
            raw=np.frombuffer(proc.stdout.read(4*octets*3*n**4),dtype='<f4').reshape(octets,3,n,n,n,n)
            assert np.min(raw)>-2e-6 and np.max(raw)<=2+2e-6
            vals,r,wall=reduce_field(raw,orb);means.append(vals);powers.append(r);planes.append(wall)
            if draw in (records//4,3*records//4):images[f'draw{draw}']=raw.copy()
        assert proc.stdout.read(1)==b'';err=proc.stderr.read();status=proc.wait()
    if status:raise RuntimeError((cmd,status,err.decode()))
    if not bench:
        np.savez_compressed(path,metadata=np.array(header),means=np.array(means),orbit_power=np.array(powers),planes=np.array(planes),orbits=shapes)
        np.savez_compressed(DATA/f'L{L}_chain{c:02d}_fields.npz',**images)
        (DATA/f'L{L}_chain{c:02d}_warm.csv').write_bytes(err)
    return L,c,time.monotonic()-start


def run(binary,workers,bench):
    DATA.mkdir(exist_ok=True,parents=True);start=time.monotonic()
    if bench:
        for L in (12,16,24):print('two records',*job(binary,L,0,True),flush=True)
        return
    jobs=[(L,c) for c in range(12) for L in (24,16,12)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        live=[pool.submit(job,binary,L,c) for L,c in jobs]
        for j,done in enumerate(as_completed(live),1):print(j,'/36',done.result(),'elapsed',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('binary',type=Path);p.add_argument('--workers',type=int,default=8);p.add_argument('--bench',action='store_true');a=p.parse_args();run(a.binary.resolve(),a.workers,a.bench)
