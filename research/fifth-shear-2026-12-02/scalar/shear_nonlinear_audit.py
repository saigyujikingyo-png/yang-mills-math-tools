"""Independent link-by-link and chain-level audit of the frozen 13-shift comparison."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

PERIOD = (12, 4, 4, 4)
ZERO = (0, 0, 0, 0)
SPACE = tuple(product(range(4), repeat=3))
FACES = ((0,1), (0,2), (0,3), (2,3), (1,3), (1,2))
ROOT = Path(__file__).resolve().parents[1]
HANDOFF = ROOT / 'math_tools/handoffs/2026-12-02'
CONFIRM_HASH = 'ce6d5ba39e227a52ddfb65a10180a95e50c7b87f52ef7fa7739c1fb214fff8e5'
ALL_HASH = 'b5b721ce3d42684539bcf80365373d610709720ee244957b16194bdad8713cc0'


def translate(x, y):
    return tuple((i+j) % n for i,j,n in zip(x,y,PERIOD))


def geometry(common=False):
    units = tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
    faces = {}
    incident = defaultdict(set)
    seed = set()
    for p in product(*(range(n) for n in PERIOD)):
        for j,(a,b) in enumerate(FACES):
            edges = {(p,a), (p,b), (translate(p,units[a]),b), (translate(p,units[b]),a)}
            faces[p,j] = edges
            for e in edges:
                incident[e].update(edges)
            if p==ZERO or (p==units[0] and a!=0):
                seed.update(edges)
    dist = dict.fromkeys(seed,0)
    front = set(seed)
    while front:
        next_front = set().union(*(incident[e] for e in front)).difference(dist)
        if next_front:
            dist.update(dict.fromkeys(next_front,1+dist[next(iter(front))]))
        front = next_front
    assert len(seed)==22 and len(dist)==3072
    core = {e for e,w in dist.items() if w<=1}
    halo = {e for e,w in dist.items() if w==2}
    def reflect(edge):
        (t,x,y,z),d = edge
        return (((1-t-int(d==0))%12,x,y,z),d)
    assert {reflect(e) for e in core}==core and {reflect(e) for e in halo}==halo
    assert all(p[0] in (10,11,0,1,2,3) and not (d==0 and p[0]==3) for p,d in halo)
    fd = np.array([min(dist[e] for e in faces[p,j]) for p in product(*(range(n) for n in PERIOD))
                   for j in range(6)]).reshape(*PERIOD,6)
    masks,near = {},[]
    for z in SPACE:
        shift=(6,*z)
        second={(translate(p,shift),d) for p,d in seed}
        radius=(min(dist[e] for e in second)-2)//2
        chosen=1 if common else radius
        masks[z]=(fd>chosen) & (np.roll(fd,shift,axis=(0,1,2,3))>chosen)
        if radius==1:
            near.append(z)
        if radius==1 or common:
            shifted={(translate(p,shift),d) for p,d in core}
            assert not (core|halo)&shifted
            assert all(not(e&core and e&shifted) for e in faces.values())
    assert len(near)==13 and len(core)==153
    return masks,near,len(halo)


def fourier(near):
    A={(0,0,0),(0,0,1),(0,1,0),(1,0,0)}
    counts=Counter(tuple((i-j)%4 for i,j in zip(a,b)) for a,b in product(A,repeat=2))
    assert counts==Counter(near)+Counter({(0,0,0):3})
    # Explicit unitary transform, rather than relying on an FFT convention.
    x=np.array(SPACE)
    U=(1j)**((x@x.T)%4)/8
    def diff(p,q): return tuple((a-b)%4 for a,b in zip(p,q))
    convolution=np.array([[diff(p,q) in near for q in SPACE] for p in SPACE],dtype=int)
    diagonal=U.conj().T@convolution@U
    assert np.array_equal(U.conj().T@U,np.eye(64))
    assert np.array_equal(diagonal,np.diag(np.diag(diagonal))) and not diagonal.imag.any()
    values=np.diag(diagonal).real.astype(int)
    # A real covariance with all six eigenlevels populated; computes C(0) as sum of /64 weights.
    weights=(np.arange(64)+1)**2
    covariance=U@np.diag(weights)@U.conj().T
    assert covariance[0,0] == weights.sum()/64
    assert np.array_equal((convolution@covariance)[0,0],values@weights/64)
    return dict(sorted(Counter(map(int,values)).items()))


def bound(x, alpha, sign):
    return float(np.mean(x)+sign*student.ppf(1-alpha,len(x)-1)*np.std(x,ddof=1)/np.sqrt(len(x)))


def endpoints(floor, cross, paired, masks):
    # Accumulate a 32-by-32 Gram across offsets; this also checks the disjoint-pair statistic.
    gram=np.zeros((len(cross),len(cross)))
    for z,mask in masks.items():
        shift=(6,*z)
        v=cross-np.roll(cross,shift,axis=(1,2,3,4))
        g=v*mask
        sums=g.sum(axis=(1,2,3,4))
        missing=(~mask).sum(axis=(0,1,2,3))
        assert min(missing)>0
        corrected=g-(~mask)*((sums/missing)[:,None,None,None,None,:])
        assert np.max(abs(corrected.sum(axis=(1,2,3,4))))<1e-11
        flat=corrected.reshape(len(cross),-1)
        gram+=flat@flat.T
    pair=np.diag(gram[::2,1::2])
    lower_eig=bound(floor,.05/3,-1)
    upper_g=bound(pair,.05/3,1)
    lower=bound(paired,.05/3,-1)
    upper=max(0,upper_g)/(2*lower_eig)
    assert lower_eig>0 and upper>0
    return {'floor_lower':lower_eig,'pair_gradient_mean':float(pair.mean()),
            'pair_gradient_upper':upper_g,'positive_pair_count':int((pair>0).sum()),
            'off_diagonal_mean':float((gram.sum()-np.trace(gram))/(len(gram)*(len(gram)-1))),
            'nonlinear_lower':lower,'affine_upper':upper,'difference_lower':lower-upper,
            'ratio_lower':lower/upper}


def audit(path,design,common=False):
    masks,near,halo=geometry(common)
    target_hash=ALL_HASH if common else CONFIRM_HASH
    with np.load(path,allow_pickle=False) as raw:
        assert sha256(path.read_bytes()).hexdigest()==target_hash
        assert raw['design_hash'].item()==sha256(design.read_bytes()).hexdigest()
        floor,cross,pair=(raw[k] for k in ('floor','cross','pair'))
    assert floor.shape==(32,) and cross.shape==(32,*PERIOD,6) and pair.shape==(32,2)
    main=endpoints(floor,cross,pair[:,0],masks)
    if common: assert main['difference_lower']>.00602586964
    else: assert main['difference_lower']>.00125423649 and main['ratio_lower']>20.59
    fraction=.8 if common else .5
    secondary=bound(pair[:,0]-fraction*pair[:,1],.05,-1)
    return {'common_exterior_shell_edges':halo,'r1_offsets':len(near),
            'spatial_multiplicities':fourier(near),'confirm':main,
            'direct_offsets':64 if common else 13,'separate_fraction':fraction,
            'separate_D_minus_fraction_UJ_lower':secondary,'cold_hot_direct_means':pair[:,0].reshape(16,2).mean(0).tolist(),
            'input_sha256':target_hash,'design_sha256':sha256(design.read_bytes()).hexdigest()}


def old_cancellation():
    folder=HANDOFF/'joint515-volume'
    with np.load(folder/'replicas.npz',allow_pickle=False) as raw:
        l,u=raw['table'][:,::4,1:3].mean(1).T
    with np.load(folder/'signed-midpoint.npz',allow_pickle=False) as raw:
        w=raw['layered'].mean(1)
    _,near,_=geometry()
    near_c=sum(w[:,*z] for z in near); all_c=w.sum(axis=(1,2,3))
    return {'D13_29l_minus16u_lower':bound(29*l-16*u-near_c,.05/3,-1),
            'D13_16l_minus3u_lower':bound(16*l-3*u-near_c,.05/3,-1),
            'D64_b_cancelled_lower':bound(64*l-all_c,.05/3,-1),
            'separate_four_fifths_lower':bound(64*l-51.2*u-.2*all_c,.05,-1)}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path,nargs='?');p.add_argument('--common',action='store_true');p.add_argument('--old',action='store_true')
    args=p.parse_args()
    folder=HANDOFF/'spatial-midpoint-return'; prefix='all-' if args.common else ''
    result=old_cancellation() if args.old else audit(args.data or folder/(prefix+'independent.npz'),folder/(prefix+'design.json'),args.common)
    print(json.dumps(result,indent=2))
