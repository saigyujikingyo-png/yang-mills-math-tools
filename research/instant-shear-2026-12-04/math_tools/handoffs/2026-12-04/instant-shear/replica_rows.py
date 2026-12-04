"""Encode independent central-replica measurements as per-endpoint Hermitian bounds."""
import argparse
from math import factorial
from pathlib import Path

import numpy as np

BOUND = 256/9


def with_constant(x):
    return np.concatenate((np.ones((*x.shape[:-1],1)),x),axis=-1)


def cross(x,y):
    a=x.conj()[..., :,None]*y[...,None,:]
    return (a+a.conj().swapaxes(-1,-2))/2


def rows(readers,sources,old_coin,new_coin,upper_source):
    """Inputs and outputs preserve one row per original outer endpoint pair."""
    n=readers.shape[0]
    if readers.shape!=(n,2,4,3) or sources.ndim!=4 or sources.shape[:3]!=(n,2,4):
        raise ValueError("need two independent four-center sets in each endpoint row")
    m=sources.shape[-1]
    if old_coin.ndim!=4 or new_coin.ndim!=4:
        raise ValueError("coin arrays require an explicit depth axis")
    k=old_coin.shape[1]
    if n<1 or m<1 or k<1 or old_coin.shape!=(n,k,3,2) or new_coin.shape!=(n,k,4,3):
        raise ValueError("need one independent three-center and four-center set per factor")
    if upper_source.shape!=(n,2,m):
        raise ValueError("two source arms must start at the same extra middle state")
    if not all(np.isfinite(x).all() for x in (readers,sources,old_coin,new_coin,upper_source)):
        raise ValueError("nonfinite inputs")
    if any(np.iscomplexobj(x) or np.max(np.abs(x))>1 for x in (readers,old_coin,new_coin)):
        raise ValueError("real old and new readers must be scaled to [-1,1]")
    old=with_constant(readers[...,:2])
    cof=np.stack([(-1)**(i+3)*np.linalg.det(np.delete(old,i,axis=-2)) for i in range(4)],axis=-1)
    det_g=np.sum(cof*readers[...,2],axis=-1)
    det_f=np.einsum('ngi,ngim->ngm',cof,sources)
    mixed=det_g[...,None]*det_f/factorial(4)
    coin_product=(np.linalg.det(with_constant(old_coin))/4)**2*(np.linalg.det(with_constant(new_coin))/16)**2
    if np.max(coin_product)>1+1e-13:
        raise ArithmeticError("determinant envelope violated")
    prefix=np.ones(n)
    weight=np.zeros(n)
    for step in range(k):
        weight+=prefix/BOUND
        prefix*=1-np.minimum(coin_product[:,step],1)
    L=weight[:,None,None]*cross(mixed[:,0],mixed[:,1])
    U=prefix[:,None,None]*cross(upper_source[:,0],upper_source[:,1])
    return dict(signed=mixed.mean(axis=1),signed_cost=BOUND*coin_product[:,0],L=L,U=U)


def selftest():
    rng=np.random.default_rng(410713)
    n,k,m=10,4,3
    a=rng.uniform(-1,1,(n,2,4,3))
    f=rng.normal(size=(n,2,4,m))+1j*rng.normal(size=(n,2,4,m))
    old=rng.choice((-1.,1.),(n,k,3,2))
    new=rng.choice((-1.,1.),(n,k,4,3))
    upper=rng.normal(size=(n,2,m))+1j*rng.normal(size=(n,2,m))
    got=rows(a,f,old,new,upper)
    for b in range(n):
        hs=[]
        for g in range(2):
            p=with_constant(a[b,g,:,:2])
            q=np.linalg.det(with_constant(a[b,g]))
            hs.append(np.array([q*np.linalg.det(np.column_stack((p,f[b,g,:,j])))/24 for j in range(m)]))
        scale=1.;w=0.
        for j in range(k):
            t=np.linalg.det(with_constant(old[b,j]))**2*np.linalg.det(with_constant(new[b,j]))**2/144
            w+=scale/BOUND
            scale*=1-t/BOUND
        np.testing.assert_allclose(got["signed"][b],np.mean(hs,axis=0),atol=2e-14)
        np.testing.assert_allclose(got["L"][b],w*cross(*hs),atol=2e-14)
        np.testing.assert_allclose(got["U"][b],scale*cross(*upper[b]),atol=2e-14)
    return n*k*m


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("input",type=Path)
    arg.add_argument("output",type=Path)
    a=arg.parse_args()
    with np.load(a.input,allow_pickle=False) as inp:
        out=rows(*(inp[key] for key in ("readers","sources","old_coin","new_coin","upper_source")))
        chain=inp["chain_id"]
        if chain.ndim!=1 or len(chain)!=len(out["L"]):raise ValueError("one chain_id per outer row required")
        with a.output.open("xb") as dst:np.savez_compressed(dst,chain_id=chain,**out)
if __name__=="__main__":main()
