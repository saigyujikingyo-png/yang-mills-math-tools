"""Reconstruct two independent arms and a delayed arm without changing the old loops."""
from pathlib import Path
import argparse, subprocess, tempfile, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
SRC=ROOT/'scalar'
UP=HERE.parent/'reflected-fourth'

def build(d,L):
    head=(SRC/'shear_propagated_inner.cpp').read_text().split('\nint main(')[0]
    orig='constexpr int side=4, volume=64, width=4;'
    assert head.count(orig)==1
    (d/'physical-transfer.hpp').write_text(head.replace(orig,f'constexpr int side={L}, volume=side*side*side, width=4;'))
    (d/'original-bridge.hpp').write_text((SRC/'shear_r1_bridge.cpp').read_text().split('\nint main(')[0])
    src=(UP/'moment.cpp').read_text()
    assert src.count("if(fixture)for(const Path*")==1
    src=src.replace("if(fixture)for(const Path*","for(const Path*")
    (d/'paths.cpp').write_text(src)
    exe=d/'paths'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffp-contract=off','-fno-tree-vectorize',
                    '-I',str(d),'-I',str(SRC),str(d/'paths.cpp'),'-o',str(exe)],check=True)
    return exe

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--second',action='store_true')
    ap.add_argument('--jobs',type=int,default=8)
    ap.add_argument('--save',action='store_true')
    ap.add_argument('--quick',action='store_true')
    args=ap.parse_args()
    dest=HERE/('repeat.npz' if args.second else 'arms.npz')
    assert not (args.save and args.quick)
    if args.save:
        assert not dest.exists()
    if (UP/'moments.npz').exists():
        ref=np.load(UP/'moments.npz',allow_pickle=False)['frames']
    else:
        ref=None
    ref2=None
    if args.second and (UP/'refresh.npz').exists():
        ref2=np.load(UP/'refresh.npz',allow_pickle=False)['frames']
    n=2 if args.quick else 64
    count=1 if args.quick else 48
    with tempfile.TemporaryDirectory() as td:
        bins={}
        for L in (4,6):
            path=Path(td)/str(L)
            path.mkdir()
            bins[L]=build(path,L)
        def once(key):
            L,i=key
            cmd=[bins[L],str(i),str(n),'420','6','40656314290199','7611304905311137' if args.second else '3456367401221903']
            rows=subprocess.check_output(cmd).decode().splitlines()
            assert len(rows)==199*n
            orig=np.array([np.fromstring(s,sep=',') for s in rows[198::199]])
            assert (orig[:,0]==i).all() and np.array_equal(orig[:,1],np.arange(n))
            if ref is not None:
                selected=55 if args.second else 149
                assert np.array_equal(orig[:,2:2+selected],ref[(L-4)//2,i,:n,:selected])
            if ref2 is not None:
                assert np.array_equal(orig[:,57:59],ref2[(L-4)//2,i,:n,33:35])
            samples=np.fromstring(','.join(s for j,s in enumerate(rows) if j%199!=198),sep=',').reshape(n,6,3,11,3)
            valid=samples.mean(axis=3)
            for j in (1,2):
                col=(valid[:,:,0]*valid[:,:,j]).mean((1,2))
                assert abs(col-orig[:,55+2*j]).max()<1e-14
            print('checked',L,i,flush=True)
            return valid,orig[:,[2+26,2+55,2+57]],hashlib.sha256(orig[:,2:].tobytes()).hexdigest()
        with ThreadPoolExecutor(args.jobs) as pool:
            result=list(pool.map(once,[(L,i) for i in range(count) for L in (4,6)]))
        items={name:np.stack([np.array(x[::2]),np.array(x[1::2])]) for name,x in zip(('means','reference','ledger_hash'),zip(*result))}
        if args.save:
            with dest.open('xb') as h:np.savez_compressed(h,**items)
        else:
            with np.load(dest,allow_pickle=False) as data:
                for name,x in items.items():
                    if args.quick and name=='ledger_hash':continue
                    y=data[name]
                    if args.quick:y=y[:,:1,:2]
                    assert np.array_equal(x,y)
        print('OK',items['means'].shape)
if __name__=='__main__':main()
