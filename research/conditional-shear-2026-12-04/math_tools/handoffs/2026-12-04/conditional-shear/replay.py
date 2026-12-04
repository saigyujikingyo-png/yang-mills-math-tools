"""Rebuild the frozen new ensembles or verify old signed-observer and character anchors."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess
import numpy as np
from mpmath import mp

HERE = Path(__file__).resolve().parent

def check_characters(exe):
    mp.dps=65
    beta=mp.mpf(2299188)/1000000
    def coefficients(r):
        if not r:
            return [mp.mpf(j==0) for j in range(43)]
        return [mp.besseli(j+1,r)/mp.besseli(1,r) for j in range(43)]
    center=[(j+1)*v for j,v in enumerate(coefficients(beta))]
    largest=0.
    for line in subprocess.check_output([str(exe),'moments'],text=True).splitlines():
        index,one,two=line.split()
        i=int(index)
        modes=[coefficients(beta*(i*(e+1)%19)*5/18) for e in range(4)]
        pole=mp.mpf(i-9)/9
        # Multiply the class polynomial by u or u^2 before angular integration.
        u=[mp.chebyu(j,pole) if abs(pole)!=1 else (j+1)*pole**j for j in range(42)]
        base=[mp.fprod(a[j] for a in modes)*u[j] for j in range(42)]
        base.extend([mp.mpf(0),mp.mpf(0)])
        xm=lambda x,j: (x[j+1]+(x[j-1] if j else 0))/2
        xb=[xm(base,j) for j in range(43)]
        den=mp.fdot(center[:41],base[:41])
        one_exact=mp.fdot(center[:41],xb[:41])/den
        two_exact=mp.fsum(center[j]*xm(xb,j) for j in range(41))/den
        largest=max(largest,abs(float(one_exact)-float(one)),abs(float(two_exact)-float(two)))
    assert largest<3e-14,largest
    return largest

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--jobs',type=int,default=6)
    p.add_argument('--out',type=Path,default=HERE/'frames.npz')
    p.add_argument('--calibration',action='store_true')
    args=p.parse_args()
    args.work.mkdir(parents=True,exist_ok=True)
    exe=args.work.resolve()/'read-wilson'
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','-fno-tree-vectorize',
                    str(HERE/'observe.cpp'),'-o',str(exe)],check=True)
    print('19 character comparisons; max absolute difference',check_characters(exe),flush=True)
    def run(key):
        side,i,count,mode=key
        path=exe.parent/f'{mode}-{side}-{i}-{count}.bin'
        if not path.exists():
            data=subprocess.check_output(['nice','-n','12',str(exe),str(side),str(i),str(count),mode])
            assert len(data)==count*53*8
            part=path.with_suffix('.part')
            part.write_bytes(data)
            os.replace(part,path)
        return np.fromfile(path,dtype='<f8').reshape(count,53)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        anchors=np.array(list(pool.map(run,[(l,0,2,'anchor') for l in (4,6)])))
        old=np.load(HERE.parent/'physical39-measure'/'frames.npz')['frames'][:,0,:2]
        np.testing.assert_array_equal(anchors[...,50:52],old[...,58:60])
        worst=max(np.abs(anchors[...,52]-old[...,55]).max(),
                  max(np.abs(np.sqrt(l)*anchors[i,...,38+j]-old[i,...,49+3*j]).max()
                      for i,l in enumerate((4,6)) for j in range(2)),
                  max(np.abs(np.sqrt(l)*(anchors[i,...,41+j]+.375*anchors[i,...,38+j])-old[i,...,50+3*j]).max()
                      for i,l in enumerate((4,6)) for j in range(2)))
        assert worst<3e-13,worst
        print('four old frames, fingerprints exact, largest control error',float(worst),flush=True)
        if args.calibration:return
        # Interleave volumes; preserve the frozen chain number within each volume.
        dest=np.empty((2,32,24,53))
        keys=[(l,i,24,'new') for i in range(32) for l in (4,6)]
        from concurrent.futures import as_completed
        futures={pool.submit(run,key):key for key in keys}
        for future in as_completed(futures):
            l,i,count,mode=futures[future]
            dest[(l-4)//2,i]=future.result()
            print(l,i,flush=True)
    assert np.isfinite(dest).all()
    np.savez_compressed(args.out,frames=dest,anchors=anchors)

if __name__=='__main__':main()
