"""Unmodified fixture stream, frame 0 of each frozen chain. No new chains."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import subprocess as sp
import tempfile
from hashlib import sha256
import numpy as np
import json
from modes import W,B,C,multipliers,lambdas
from frozen import base
from walk import anchors, P,Q,A as constA,B as constB


def make(folder,jobs):
    folder=Path(folder)
    exe=folder/'worker'
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',
            str(base.parents[3]/'scalar/shear_corner_arms.cpp'),'-o',str(exe)],check=True)
    def run(i):
        raw=sp.check_output([str(exe),str(i),'1','512','6','256','710713440423','1'])
        assert len(raw)==525408
        (folder/f'{i:02d}.bin').write_bytes(raw)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(run,range(32)))


def symbols():
    p=np.array([0,1,3,4,3,1])
    k=np.stack(np.meshgrid(p,p,p,indexing='ij'))
    lam=k.sum(0)-k
    d=np.zeros((3,6,6,6))
    for v in np.ndindex(6,6,6):
        t=tuple(int(p[j]) for j in v)
        assert tuple(lam[(slice(None),)+v])==lambdas(t)
        d[(slice(None),)+v]=list(map(float,multipliers(t)))
    e=np.exp(-2.*lam)
    y=np.divide(1.,lam,out=np.zeros_like(d),where=lam!=0)
    chord=(8*y-1)/7*np.exp(-2)+(8-8*y)/7*np.exp(-16)
    def heat(co):
        return sum(float(a)*np.exp(-2*i) for a,i in zip(co,[1,6,8]))
    plane=heat(W)+heat(B)*(y-.45)-heat(C)*(d-1)
    avg=np.ones_like(d)
    for i in range(3):
        for j in range(3):
            q=P if i==j else Q
            avg[i]*=float(constA(q))-float(constB(q))*np.exp(-2*k[j])
    val=lambda row: sum(float(c)*np.exp(-2*i) for i,c in enumerate(row))
    a,b,c=map(val,anchors()[:3])
    lower=a+b*(d-1)+c*(.45-y)
    return lam,d,y,e,chord,plane,avg,lower


def direct_walk(slice_a,slice_b):
    # Matrix exponential on the ring, separately from the three-dimensional FFT.
    eye=np.eye(6)
    v,U=np.linalg.eigh(2*eye-np.roll(eye,1,axis=1)-np.roll(eye,-1,axis=1))
    semigroup=(U*np.exp(-2*v))@U.T
    assert np.min(semigroup)>0 and max(abs(semigroup.sum(axis=1)-1))<1e-14
    h=slice_b.reshape(3,6,6,6).transpose(0,3,2,1).copy()
    for i in range(3):
        for axis in range(3):
            q=P if i==axis else Q
            mat=float(constA(q))*eye-float(constB(q))*semigroup
            h[i]=np.moveaxis(np.tensordot(mat,h[i],axes=(1,axis)),0,axis)
    return np.mean(slice_a*h.transpose(0,3,2,1).reshape(3,216))


def run(folder):
    raw=np.loadtxt(base/'chains.csv',delimiter=',')[::192,2:]
    lam,d,y,e,chord,plane,avg,lower=symbols()
    def vec(x):
        return np.fft.fftn(x.reshape(3,6,6,6).transpose(0,3,2,1),
                           axes=(1,2,3),norm='ortho')
    g=sha256()
    count=negative=0
    errs=np.zeros(5)
    rows=[]
    for i in range(32):
        buf=(Path(folder)/f'{i:02d}.bin').read_bytes()
        g.update(buf)
        data=np.frombuffer(buf,dtype='<f8')
        assert np.array_equal(data[-12:],raw[i])
        outer=data[:8*216*32].reshape(2,8,216,4,4)
        off=i%4
        assert np.array_equal(outer[0,off::4,:,1:],outer[1,off::4,:,1:])
        waves=data[8*216*32:-12].reshape(2,8,3,216)
        test=[]
        arms=[]
        for j,w in enumerate(waves):
            v=[vec(z) for z in w]
            errs[0]=max(errs[0],max(np.max(abs(z.sum(axis=0))) for z in v))
            errs[1]=max(errs[1],max(np.max(abs(z[lam==0])) for z in v))
            for r in (1,2):
                cross=[]
                for c in (off,off+4):
                    a,b=v[(c-r)%8],v[(c+r)%8]
                    prod=(a.conj()*b).real/(3*216)
                    cross.append(prod)
                    if j:
                        direct=direct_walk(w[(c-r)%8],w[(c+r)%8])
                        errs[4]=max(errs[4],abs(direct-(avg*prod).sum()))
                        for z in (a,b):
                            # On a single arm the spatial certificate really is PSD.
                            residual=(((plane-e)*abs(z)**2).sum(axis=0))
                            assert residual.min()>-1.e-13
                            assert ((avg-lower)*abs(z)**2).min()>-1.e-13
                pro=sum(cross)/2
                test.extend([pro.sum(),(pro*d).sum(),(pro*y).sum()])
                if not j:
                    continue
                out=[]
                for val in range(1,9):
                    mask=lam==val
                    s=pro[mask]
                    count+=len(s)
                    negative+=int((s<0).sum())
                    out.append([s.sum(),s[s>0].sum(),s[s<0].sum(),
                                ((chord-e)*pro)[mask].sum(),((plane-e)*pro)[mask].sum()])
                # Both signs of every mode, not an absolute value or a same-arm square.
                a0=np.array(out)
                errs[2]=max(errs[2],np.max(abs(a0[:,0]-a0[:,1]-a0[:,2])))
                arms.append((out,((plane-e)*pro).sum(axis=0),[pro.sum(),(pro*e).sum(),
                           (pro*(1-e)).sum(),(pro*(chord-e)).sum(),(pro*(plane-e)).sum(),
                           (pro*avg).sum(),(pro*(avg-lower)).sum()]))
        errs[3]=max(errs[3],np.max(abs(np.array(test)-raw[i])))
        rows.append(arms)
    assert max(errs)<3e-13
    products=[]
    for j in range(2):
        m,n,a=map(np.array,zip(*(row[j] for row in rows)))
        products.append(dict(lag=2+2*j,shell_means=m.mean(axis=0).round(15).tolist(),
                             signed_totals=a.mean(axis=0).round(15).tolist(),
                             below_plane=int((n < -1.e-17).sum()),
                             above_plane=int((n > 1.e-17).sum())))
    return dict(sha256_first_binary=g.hexdigest(),frame=0,chains=32,original_values=int(raw.size),
                max_errors=[float('%.5g'%x) for x in errs],signed_count=count,
                negative_count=negative,shell_columns=['sum','positive','negative','chord-Q','plane-Q'],
                total_columns=['H','Q','H-Q','chord-Q','plane-Q','Dbar','Dbar-lower'],checks=products,
                scope='first-frame implementation check only; no ratio or new event')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--directory')
    cli.add_argument('--jobs',type=int,default=2)
    args=cli.parse_args()
    if args.directory:
        result=run(args.directory)
    else:
        with tempfile.TemporaryDirectory() as folder:
            make(folder,args.jobs)
            result=run(folder)
    print(json.dumps(result,indent=2))
