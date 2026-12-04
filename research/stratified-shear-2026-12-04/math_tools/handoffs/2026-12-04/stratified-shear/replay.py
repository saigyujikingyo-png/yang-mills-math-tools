"""Re-observe the first 12 original frames of 16 chains per box."""
from hashlib import sha256
import argparse
import concurrent.futures
import os
from pathlib import Path
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
def validate(new, old, smooth=False):
    np.testing.assert_array_equal(new[..., 53:55], old[..., 58:60])
    if smooth:
        out=[]
        for i in range(2):
            difference=float(np.max(np.abs(new[i,...,55]-old[i,...,55])))
            assert difference<3e-13, difference
            out.append(difference)
        return out
    worst = [0., 0.]
    for box, side in enumerate((4, 6)):
        resp = new[box, ..., :15].reshape(16, 12, 5, 3)
        for j in range(2):
            for arr, index in ((resp[..., 0, j], 49+3*j),
                               (resp[..., 1, j]+.375*resp[..., 0, j], 50+3*j)):
                error = np.max(np.abs(np.sqrt(side)*arr-old[box, ..., index]))
                worst[box] = max(worst[box], error)
                if error > 3e-13:
                    raise ValueError((side, index, error))
        np.testing.assert_allclose(new[box,...,45],old[box,...,52],atol=3e-13,rtol=0)
        np.testing.assert_allclose(new[box,...,47],new[box,...,48],atol=3e-13,rtol=0)
    return worst

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--source',type=Path,default=HERE.parent/'physical39-measure/frames.npz')
    p.add_argument('--out',type=Path,default=HERE/'frames.npz')
    p.add_argument('--jobs',type=int,default=4)
    p.add_argument('--smooth',action='store_true')
    p.add_argument('--rank',action='store_true')
    args=p.parse_args()
    args.directory.mkdir(parents=True,exist_ok=True)
    exe=args.directory.resolve()/('smooth' if args.smooth else 'observer')
    flags=[]
    columns=56 if args.smooth else 55
    if args.smooth:
        src=(HERE.parent/'joint-rectangle/observer.cpp').read_bytes()
        # Only the independently checked Wilson tile and its Bessel coefficients are included.
        pinned=(HERE/'inputs.sha256')
        if pinned.is_file():
            assert (sha256(src).hexdigest()+'  math_tools/handoffs/2026-12-04/joint-rectangle/observer.cpp') in pinned.read_text().splitlines()
        head=src.decode().split('namespace rect {',1)[1].split('template<int period=nt>',1)[0]
        head=head.replace('using Five=std::array<Three,5>;','constexpr double beta=2.299188;')
        (exe.parent/'tile39.hpp').write_text('#include <cassert>\nnamespace rect {\n'+head+'}\n')
        flags=['-DSTRATA_SMOOTH','-I',str(exe.parent)]
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','-fno-tree-vectorize',
                    *flags,str(HERE/'observe.cpp'),'-o',str(exe)],check=True)
    count=48 if args.rank else 12
    if args.rank and not args.smooth:
        p.error('rank confirmation uses the frozen four-edge integration')
    def run(key):
        side,chain=key
        path=exe.parent/f'{exe.name}-{int(args.rank)}-{side}-{chain:02}.bin'
        if not path.exists():
            data=subprocess.check_output(['nice','-n','12',str(exe),str(side),str(chain),str(count),*(['rank'] if args.rank else [])])
            temp=path.with_suffix('.part')
            temp.write_bytes(data)
            os.replace(temp,path)
        return key,np.fromfile(path,dtype='<f8').reshape(count,columns)
    data=np.empty((32,count,columns) if args.rank else (2,16,count,columns))
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        keys=[(6,i) for i in range(32)] if args.rank else [(side,i) for i in range(16) for side in (4,6)]
        futures=[pool.submit(run,key) for key in keys]
        for future in concurrent.futures.as_completed(futures):
            (side,i),arr=future.result()
            if args.rank: data[i]=arr
            else: data[(side-4)//2,i]=arr
            print(side,i,flush=True)
    with np.load(args.source,allow_pickle=False) as upstream:
        old=upstream['frames']
    if args.rank:
        np.testing.assert_array_equal(data[...,53:55],old[...,58:])
        gap=float(np.abs(data[...,55]-old[...,55]).max())
        assert gap<3e-13
    else:
        gap=validate(data,old[:,:16,:12],args.smooth)
    print('Max old field-row error',gap)
    np.savez_compressed(args.out,frames=data)
if __name__=='__main__':
    main()
