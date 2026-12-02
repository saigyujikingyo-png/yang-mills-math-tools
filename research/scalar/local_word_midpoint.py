"""Check the positive midpoint window and read it on the two complementary Wilson slabs."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import prod

import numpy as np

from .local_word_slab import DATA, TASKS, name


def finite_markov():
    t=((3,1),(1,2))
    states=list(product(range(2),repeat=2))
    z=0
    corr={2:0,3:0}
    for path in product(range(2),repeat=6):
        mass=prod(t[path[i-1]][x] for i,x in enumerate(path))
        z+=mass
        for d in corr:
            corr[d]+=mass*path[0]*path[d]
    midpoint=F(2*(corr[2]-corr[3]),z)
    norms=[F(0)]*4
    exact=F(0)
    for x,y in states:
        weights={(a,b):t[x][a]*t[a][b]*t[b][y] for a,b in states}
        k=sum(weights.values())
        endpoints=F(k*k,z)
        g={(a,b):F(a-b) for a,b in states}
        exact+=endpoints*(sum(g[s]*weights[s] for s in states)/k)**2
        for depth in range(4):
            norms[depth]+=endpoints*sum(g[s]**2*weights[s] for s in states)/k
            # A complete Gibbs sweep on the two inner spins (backward operator).
            for index in (1,0):
                new={}
                for s in states:
                    alternatives=[v for v in states if v[1-index]==s[1-index]]
                    new[s]=sum(weights[v]*g[v] for v in alternatives)/sum(weights[v] for v in alternatives)
                g=new
    assert midpoint==exact and all(a>b for a,b in zip(norms,norms[1:])) and norms[-1]>=exact
    return str(exact)


def finite_spectrum():
    lambdas=[F(1),F(5,6),F(2,3),F(1,3)]
    a=[[F(1+3*i+2*j,10) for j in range(4)] for i in range(4)]
    checks=0
    for half in (7,8,9,10):
        for width,k in ((1,1),(2,2)):
            s=(half-width-k)//2
            u=half-width-k-s
            for time in (1,2):
                z=sum(x**(2*half) for x in lambdas)
                mid=F(0)
                transported=F(0)
                band=F(0)
                left,right=F(1,2),F(5,6)
                for i,x in enumerate(lambdas):
                    for j,y in enumerate(lambdas):
                        weight=a[i][j]**2*x**(2*half-2*width-time)*y**time/z
                        ratio=y/x
                        transported+=weight*ratio**(2*u-time)*(1-ratio**k)**2
                        mid+=a[i][j]**2*x**(2*s)*y**(2*u)*(x**k-y**k)**2/z
                        if left<=ratio<=right:
                            band+=weight
                assert transported==mid and 0<band*left**(2*u-time)*(1-right**k)**2<=mid
                checks+=1
    return checks


def archive():
    from .local_word_slab import HERE
    import sys
    sys.path.insert(0,str(HERE))
    from wilson_exchange_parity import four_link_moments
    from .local_word_slab import SOURCE
    raw={}
    digests={}
    worst=0.
    expansion_error=0.
    for chain,draw in TASKS:
        key=name(chain,draw)
        with np.load(DATA/(key+".npz")) as src, np.load(DATA/(key+"_reflected.npz")) as ref:
            left=src["means"]
            right=ref["means"]
        assert right.shape==left[1].shape
        digests[key]=sha256(right.tobytes()).hexdigest()
        # Both zero-sweep slices correspond to recorded physical fields at shifted times.
        u=np.fromfile(SOURCE/(key+".f32"),dtype="<f4").astype(float).reshape(6,12,12,12,4,4)
        u/=np.linalg.norm(u,axis=-1,keepdims=True)
        ref_mean=np.roll(four_link_moments(u)[0],-1,axis=0)
        worst=max(worst,float(np.max(np.abs(right[:,:,0]-ref_mean[:,None]))))
        diff=left[1]-right
        d=diff.mean(axis=1)
        # Reflection reverses the difference on the complementary half of the circle.
        reflected=-(d*np.roll(d,-3,axis=0)).mean(axis=(0,2,3))
        l,r=left[1].mean(axis=1),right.mean(axis=1)
        back_l,back_r=np.roll(l,-3,axis=0),np.roll(r,-3,axis=0)
        expanded=l*back_r+r*back_l-l*back_l-r*back_r
        expansion_error=max(expansion_error,float(np.max(abs(expanded+d*np.roll(d,-3,axis=0)))))
        n=diff.shape[1]
        same=((diff.sum(axis=1)**2-(diff**2).sum(axis=1))/(n*(n-1))).mean(axis=(0,2,3))
        raw[chain,draw]=(left.mean(axis=2),reflected,same)
    assert worst<2e-13 and expansion_error<2e-14
    pairs=[]
    for first in (0,2,4,6):
        measurements=[]
        for draw in (16,48):
            a,q0,u0=raw[first,draw]
            b,q1,u1=raw[first+1,draw]
            delta=a-b
            cols=[]
            for ix,gap in ((0,2),(0,3),(1,3)):
                val=delta[ix]
                cols.append((val*np.roll(val,-gap,axis=0)).mean(axis=(0,2,3))/2)
            cols.extend([(q0+q1)/2,(u0+u1)/2])
            measurements.append(np.array(cols))
        pairs.append(np.mean(measurements,axis=0))
    pairs=np.stack(pairs)
    difference=pairs[:,3]-2*(pairs[:,0]-pairs[:,2])
    base=pairs[:,:,0].mean(axis=0)
    # At zero sweeps the centered two-replica estimates and single-field difference
    # use different subtractions; the latter includes a cross-chain noise difference.
    assert abs(base[1]-base[2])<1e-14
    summary=dict(names=["C2_width2","C3_width2","C3_width3","midpoint","same_root_upper"],
                 sweeps=[0,1,4,12],mean=pairs.mean(axis=0).tolist(),
                 chain_pair_se=(pairs.std(axis=0,ddof=1)/2).tolist(),
                 four_pairs=pairs.tolist(),mirror_zero_error=worst,reflected_sha256=digests,
                 max_same_roots_expansion_error=expansion_error,
                 mixed_width_discrepancy_mean=difference.mean(axis=0).tolist(),
                 mixed_width_discrepancy_se=(difference.std(axis=0,ddof=1)/2).tolist())
    print("12 sweeps, mean and chain-pair standard error")
    for label,mu,se in zip(summary["names"],pairs.mean(axis=0)[:,-1],pairs.std(axis=0,ddof=1)[:,-1]/2):
        print(label,mu,se)
    (DATA/"midpoint.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    print("exact half-circle",finite_markov(),"positive band checks",finite_spectrum())
    archive()
