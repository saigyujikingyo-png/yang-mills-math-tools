"""Reproduce the split-chain spatial shear measurements for the closed spectral window."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


ROOT=Path(__file__).resolve().parents[1]
STAGE=ROOT/'math_tools/handoffs/2026-12-03/spatial-tail'
DESIGN=STAGE/'design.json'
CPP=Path(__file__).with_name('shear_spatial_tail.cpp')


def generate(group,path,workers):
    spec=json.loads(DESIGN.read_text())
    cohort=spec[group]
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'measure'
        subprocess.run(['g++','-std=c++17','-O3','-march=native',CPP,'-o',exe],check=True)
        def run(chain):
            args=[chain,cohort['frames'],spec['warmup'],spec['stride'],cohort['seed']]
            raw=subprocess.check_output([exe,*map(str,args)])
            data=np.loadtxt(BytesIO(raw),delimiter=',',ndmin=2)
            assert data.shape==(cohort['frames'],52) and np.all(np.isfinite(data))
            assert np.all(data[:,0]==chain) and np.array_equal(data[:,1],np.arange(cohort['frames']))
            return data[:,2:]
        with ThreadPoolExecutor(workers) as pool:
            frames=np.stack(list(pool.map(run,range(cohort['chains']))))
    np.savez_compressed(path,frames=frames,group=group,design_sha256=sha256(DESIGN.read_bytes()).hexdigest())
    print(json.dumps({'group':group,'shape':list(frames.shape),'sha256':sha256(path.read_bytes()).hexdigest()}))


def fixture():
    from .shear_color_fields import multiply
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'measure'
        subprocess.run(['g++','-std=c++17','-O3',CPP,'-o',exe],check=True)
        raw=subprocess.check_output([exe,'--fixture'])
    shape=(32,4,4,4,4,4); n=int(np.prod(shape))*8
    field=np.frombuffer(raw[:n],dtype=np.float64).reshape(shape)
    ref=np.fromstring(raw[n:].decode(),sep=',')[2:]
    dot=lambda u,v:np.sum(u*v,axis=-1)
    forward=lambda x,d:np.roll(x,-1,axis=(0,3,2,1)[d])
    slide=lambda x,j:np.roll(x,-j,axis=0)
    mean=lambda x:x.mean(axis=(1,2,3))
    def faces(i,j):
        u=field[...,i,:]; v=field[...,j,:]
        a=multiply(u,forward(v,i)); b=multiply(v,forward(u,j))
        plaquette=dot(a,b)
        long_face=dot(multiply(a,forward(forward(v,i),j)),
                      multiply(v,multiply(forward(v,j),forward(forward(u,j),j))))
        return plaquette,long_face
    orientations=[]
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        x,rx=faces(i,k); y,ry=faces(j,k)
        words=np.column_stack((mean(x-y),mean(rx-ry),mean(faces(k,i)[1]-faces(k,j)[1]),mean(x*x-y*y)))
        bond=mean(faces(0,i)[0]-faces(0,j)[0])+(words[:,0]+slide(words[:,0],1))/2
        f=bond-slide(bond,1)
        cols=[]
        for lag in range(3):
            gram=words.T@slide(words,lag)/len(f)
            cols.extend(((gram+gram.T)/2)[np.triu_indices(4)])
        for lag in range(4): cols.extend((slide(f,lag)-slide(f,-lag-2))@words/(2*len(f)))
        for lag in range(4): cols.append(-np.mean(slide(f,-2)*slide(f,lag)))
        orientations.append(cols)
    error=float(np.max(abs(ref-64*np.mean(orientations,axis=0))))
    assert len(ref)==50 and error<1e-12
    return {'whole_field_columns':50,'max_absolute_difference':error}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('training','holdout','fixture'))
    parser.add_argument('--data',type=Path)
    parser.add_argument('--workers',type=int,default=8)
    args=parser.parse_args()
    if args.mode=='fixture': print(json.dumps(fixture(),indent=2))
    else: generate(args.mode,args.data or STAGE/(args.mode+'.npz'),args.workers)
