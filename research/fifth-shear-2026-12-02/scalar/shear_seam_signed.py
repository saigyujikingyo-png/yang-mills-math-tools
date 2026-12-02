"""Signed projections for a fixed shear source, from a common Wilson circle and common score."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .d4_tree_refresh import multiply,CONJ


ROOT=Path(__file__).resolve().parents[1]
CARD=ROOT/'math_tools/handoffs/2026-12-02/signed-shift-audit'
DESIGN=CARD/'seam-design.json'


def inspect_chain(raw,i,frames):
    a=np.loadtxt(raw,delimiter=',')
    assert a.shape==(frames,17) and np.all(a[:,0]==i) and np.array_equal(a[:,1],np.arange(frames))
    assert np.isfinite(a).all()
    return a[:,2:]


def generate(dest,workers,existing):
    d=json.loads(DESIGN.read_text())
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'seam'
        if existing is None:
            subprocess.run(['g++','-O3','-march=native','-std=c++17',Path(__file__).with_suffix('.cpp'),'-o',binary],check=True)
        def run(i):
            if existing is not None:
                data=existing/f'seam-{i:02}.csv'
            else:
                args=[binary,str(i),*(str(d[k]) for k in ('frames','warmup','stride','seed'))]
                data=BytesIO(subprocess.check_output(args))
            return inspect_chain(data,i,d['frames'])
        with ThreadPoolExecutor(workers) as pool:
            a=np.stack(list(pool.map(run,range(d['chains']))))
    np.savez_compressed(dest,frames=a,design_hash=sha256(DESIGN.read_bytes()).hexdigest())


def mul(x,y):
    ends=[a*b for a in x for b in y]
    return np.array([min(ends),max(ends)])


def sub(x,y): return x-y[::-1]


def square(x):
    return np.array([0 if x[0]<=0<=x[1] else min(x*x),max(x*x)])


def positive_ratio(x,y):
    if y[0]<=0: raise ValueError('denominator is unresolved')
    return mul(x,1/y[::-1])


def projections(rect,pad,physical):
    # The optional padding puts each bounded raw observable in the finite spatial volume's time vacuum.
    interval=rect+np.array([-pad,pad]); B=interval[-1]
    results=[]
    for buffer in (0,1):
        s0=interval[buffer]; s1=interval[buffer+2]
        row={'source_buffer':buffer,'norm_interval':s0.tolist(),'four_step_moment_interval':s1.tolist()}
        if s0[0]>0 and B[0]>0:
            c=positive_ratio(s1,s0)
            if physical:
                c=np.array([max(0.,c[0]),min(1.,c[1])])
                if c[0]>c[1]: raise ValueError('moment rectangle misses the positive transfer constraints')
            a=[sub(interval[6+buffer+4+j],mul(c,interval[6+buffer+j])) for j in range(3)]
            den=mul(s0,B)
            C=positive_ratio(sub(mul(a[0],a[2]),square(a[1])),den)
            plus=positive_ratio(square(a[0]+a[2]),den)
            minus=positive_ratio(square(sub(a[0],a[2]))+4*square(a[1]),den)
            midpoint=positive_ratio(4*square(a[1]),den)
            row.update(c_interval=c.tolist(),centered_response_intervals=[x.tolist() for x in a],
                       cross_projection_interval=C.tolist(),plus_projection_interval=plus.tolist(),
                       minus_projection_interval=minus.tolist(),midpoint_4d_projection_interval=midpoint.tolist())
        results.append(row)
    return results


def analyze(path):
    with np.load(path,allow_pickle=False) as raw:
        assert raw['design_hash'].item()==sha256(DESIGN.read_bytes()).hexdigest()
        a=raw['frames']
    d=json.loads(DESIGN.read_text()); assert a.shape==(d['chains'],d['frames'],15)
    x=a.mean(axis=1); n=len(x); mean=x.mean(axis=0); se=x.std(axis=0,ddof=1)/np.sqrt(n)
    width=student.isf(.05/30,n-1)*se; rect=np.stack([mean-width,mean+width],axis=1)
    # An independent .015 purity working endpoint gives S_8 < .43 (see card).
    thermal=8192*(.43**26+.43**28)
    return {'labels':['W'+str(j) for j in d['moment_lags']]+['J'+str(j) for j in d['response_lags']]+['B'],
            'whole_chain_means':mean.tolist(),'whole_chain_standard_errors':se.tolist(),
            'same_data_two_sided_endpoints':rect.tolist(),'cold_hot_norm':x[:,0].reshape(-1,2).mean(0).tolist(),
            'thermal_working_region':projections(rect,0,False),
            'thermal_to_vacuum_max_error_on_purity_event':thermal,
            'vacuum_on_separate_purity_event':projections(rect,thermal,True),
            'input_sha256':sha256(path.read_bytes()).hexdigest()}


def fixture():
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'check'
        subprocess.run(['g++','-O3','-std=c++17',Path(__file__).with_suffix('.cpp'),'-o',binary],check=True)
        data=subprocess.check_output([binary,'--fixture'])
    shape=(224,4,4,4,4,4); size=int(np.prod(shape))*8
    u=np.frombuffer(data[:size],dtype=np.float64).reshape(shape)
    expected=np.fromstring(data[size:].decode(),sep=',')[2:]
    # C++ numbers sites with x fastest. Recompute using whole-field array translations.
    axes=(0,3,2,1); z=u[...,3,:]; dot=lambda a,b:np.sum(a*b,axis=-1)
    def plus(x,j):return np.roll(x,-1,axis=axes[j])
    staples=[]; faces=[]
    for j in range(3):
        side=u[...,j,:]; top=plus(side,3)
        front=multiply(multiply(side,plus(z,j)),top*CONJ)
        back=np.roll(multiply(multiply(side*CONJ,z),top),1,axis=axes[j])
        staples.append(front+back);faces.append(dot(z,front))
        if j==0: time_difference=front-back
    g=staples[1]-staples[2]; force=2.299188*sum(staples)
    p=dot(z,g); score=3*p-dot(g,force)+p*dot(z,force)
    H=2.299188*(dot(g,time_difference)-p*dot(z,time_difference))
    spatial=(1,2,3); M=(faces[1]-faces[2]).mean(axis=spatial)
    def electric(j):
        return dot(multiply(u[...,0,:],plus(u[...,j,:],0)),multiply(u[...,j,:],plus(u[...,0,:],j)))
    E=(electric(1)-electric(2)).mean(axis=spatial); bond=E+(M+np.roll(M,-1))/2
    F=bond-np.roll(bond,-1); density=H.mean(axis=spatial)/2
    observed=[-64*np.mean(np.roll(F,2)*np.roll(F,-j)) for j in (0,2,4,6,8,10)]
    for j in range(8):
        val=32*np.mean(density*(np.roll(F,-j)+np.roll(F,j+2)))
        if j==0:val+=np.mean(dot(g,g)-p*p)/4
        observed.append(val)
    observed.append(np.mean(score**2)/2)
    error=float(np.max(np.abs(observed-expected)))
    assert error<5e-13
    # Direct differentiation of all spatial plaquettes touching one z link in F_0.
    idx=(0,1,2,3); x=z[idx].copy(); tangent=np.array([0.,1.,0.,0.]);tangent-=x*dot(x,tangent)
    tangent/=np.linalg.norm(tangent);eps=2e-5
    def shifted_M(angle):
        moved=z.copy();moved[idx]=np.cos(angle)*x+np.sin(angle)*tangent
        traces=[]
        for j in (1,2):
            s=u[...,j,:]
            traces.append(dot(multiply(s,plus(moved,j)),multiply(moved,plus(s,3))))
        return float((traces[0][0]-traces[1][0]).mean())
    numerical=(shifted_M(eps)-shifted_M(-eps))/(4*eps)
    contact_error=abs(numerical-dot(g[idx],tangent)/128)
    assert contact_error<2e-10
    return {'whole_field_columns':len(observed),'max_absolute_error':error,
            'explicit_F0_derivative_absolute_error':float(contact_error)}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['generate','report','fixture']); p.add_argument('--data',type=Path,default=CARD/'seam-frames.npz')
    p.add_argument('--workers',type=int,default=4); p.add_argument('--existing-csv',type=Path)
    args=p.parse_args()
    if args.mode=='generate': generate(args.data,args.workers,args.existing_csv)
    else: print(json.dumps(fixture() if args.mode=='fixture' else analyze(args.data),indent=2))
