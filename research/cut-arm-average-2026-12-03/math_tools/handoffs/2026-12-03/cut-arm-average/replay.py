"""Read original immutable seeds and independently verify every raw polynomial coefficient."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
from hashlib import sha256
from io import BytesIO
import numpy as np
import subprocess,tempfile,time
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'z2-color-paths'
CUT=HERE.parent/'cut-balance'
def build(tmp):
    head=(OLD/'observe.cpp').read_text().split('int main(int argc,char** argv)')[0]
    (tmp/'z2-frozen-engine.hpp').write_text(head)
    exe=tmp/'arms'
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-tree-vectorize','-I',str(tmp),'-I',str(OLD),'-I',str(CUT),str(HERE/'arms.cpp'),'-o',str(exe)],check=True)
    return exe
def run(args):
    with tempfile.TemporaryDirectory() as out:
        exe=build(Path(out))
        star=CUT/'star.npz'
        assert sha256(star.read_bytes()).hexdigest()=='e7e101888a85a717746f8666f6fbb23982420c6ac8637f3bbe006f355de33e9b'
        raw=np.load(star,allow_pickle=False)['frames']
        expected=raw[:,:,:,[3,5,6],:][...,[3,4,5,8,9,10,13,14,15]].reshape(2,32,96,3,3,3).swapaxes(3,4)
        old=None if args.store else np.load(HERE/'arms.npz',allow_pickle=False)['frames']
        schedule=[(L,id) for id in range(args.count) for L in (6,4)]
        tic=time.monotonic()
        def one(pair):
            L,id=pair
            k=L//2-2
            dst=Path(args.store)/('%d-%02d.npy'%(L,id)) if args.store else None
            if dst and dst.exists():
                x=np.load(dst,allow_pickle=False)
            else:
                a=np.loadtxt(BytesIO(subprocess.check_output([str(exe),str(L),str(id),str(args.frames)])),delimiter=',',ndmin=2)
                assert a.shape==(args.frames,92) and np.all(a[:,0]==id) and np.array_equal(a[:,1],np.arange(args.frames))
                x=a[:,2:].copy()
            assert x.shape==(args.frames,90) and np.isfinite(x).all()
            err=np.max(abs(x[:,:27].reshape(-1,3,3,3)-expected[k,id,:args.frames]))
            assert err<1e-12,(pair,err)
            if dst:
                np.save(dst,x,allow_pickle=False)
            else:
                assert np.array_equal(x.view('u8'),old[k,id,:args.frames].view('u8'))
            print('ok',pair,round(time.monotonic()-tic,1),err,flush=True)
            return err
        with ThreadPoolExecutor(args.jobs) as pool:
            results=list(pool.map(one,schedule))
        print(len(results),'verified, largest raw difference',max(results))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--store',help='research mode, directory for separate stream arrays')
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--frames',type=int,default=2)
    run(p.parse_args())
