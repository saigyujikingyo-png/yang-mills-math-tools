"""Exact 24-direction shear geometry and a two-link triangle on the original cubic lattice."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[4]


def directions():
    roots = []
    for i, j in combinations(range(4), 2):
        for a, b in product((-1, 1), repeat=2):
            v = [0] * 4
            v[i], v[j] = a, b
            roots.append(tuple(v))
    return roots


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def triangle_words():
    # 0 -> e1+e2 -> e1+e3 -> 0. Each diagonal has two shortest paths.
    return [p+q+r for p, q, r in product(permutations((1,2)),permutations((-2,3)),permutations((-3,-1)))]


def cyclic_length(word):
    path = []
    for step in word:
        if path and path[-1] == -step:
            path.pop()
        else:
            path.append(step)
    while len(path)>=2 and path[0]==-path[-1]:
        path=path[1:-1]
    return len(path)


def check():
    roots = directions()
    rootset = set(roots)
    triangles = {(r,s) for r in roots for s in roots
                 if tuple(x-y for x,y in zip(r,s,strict=True)) in rootset}
    spans = Counter(max(0,r[3],s[3])-min(0,r[3],s[3]) for r,s in triangles)
    assert spans == {0:48,1:144}
    def site_reflect(v):
        return v[:3]+(-v[3],)
    assert all((site_reflect(r),site_reflect(s)) in triangles for r,s in triangles)
    standard = [tuple(s*int(i==j) for i in range(4)) for j in range(4) for s in (-1,1)]
    body = [tuple(F(k,2) for k in v) for v in product((-1,1),repeat=4)]
    def transport(v):
        a,b,c,d=v
        return a+b, a-b, c+d, c-d
    assert {transport(v) for v in standard+body}==set(roots)
    # B = n n^t - I/4 with n=r/sqrt(2). Use flattened 4x4 real matrices.
    forms = [tuple(F(r[i]*r[j],2)-F(i==j,4) for i,j in product(range(4),repeat=2)) for r in roots]
    basis = [tuple(int((i,j) in ((a,b),(b,a))) for i,j in product(range(4),repeat=2))
             for a,b in combinations(range(4),2)]
    basis += [tuple(int((i,j)==(a,a))-int((i,j)==(3,3)) for i,j in product(range(4),repeat=2)) for a in range(3)]
    for s in basis:
        assert tuple(sum(dot(b,s)*b[j] for b in forms)/2 for j in range(16))==s
    for i,j,k,l in product(range(4),repeat=4):
        assert sum(r[i]*r[j]*r[k]*r[l] for r in roots)==4*((i==j)*(k==l)+(i==k)*(j==l)+(i==l)*(j==k))
    def sixth(v):
        return F(sum(dot(r,v)**6 for r in roots),dot(v,v)**3)
    assert (sixth((1,0,0,0)),sixth((1,1,0,0)))==(12,18)
    words=triangle_words()
    lengths=Counter(cyclic_length(w) for w in words)
    assert words[0]==(1,2,-2,3,-3,-1) and lengths[0]==1
    for w in words:
        point=[0]*3
        multiplicity=Counter()
        for step in w:
            i=abs(step)-1
            if step<0:
                point[i]-=1
            multiplicity[tuple(point),i]+=1
            if step>0:
                point[i]+=1
        assert point==[0]*3
        assert bool(cyclic_length(w))==any(c==1 for c in multiplicity.values())
    return {"directions":len(roots),"traceless_basis_reconstructed":len(basis),
            "rooted_oriented_triangles_by_time_span":dict(sorted(spans.items())),
            "normalized_sixth_moments_of_unnormalized_roots":[12,18],
            "routed_triangle_counts_by_cyclic_length":dict(sorted(lengths.items())),
            "independent_cubic_Haar_mean_of_path_average":"1/8","independent_native_triangle_Haar_mean":"0"}


def archive(data):
    import numpy as np
    sys.path.insert(0,str(ROOT))
    from scalar.radial_shell_pilot import AXIS, SHAPE, multiply

    words=triangle_words()
    inverse=np.array([1.,-1.,-1.,-1.])
    even=np.indices(SHAPE[:4]).sum(axis=0)%2==0
    def word_value(u,word):
        result=np.broadcast_to(np.array([1.,0.,0.,0.]),u.shape[:4]+(4,))
        shifts=[0]*4
        for step in word:
            mu=abs(step)
            axis=AXIS[mu]
            if step<0:
                shifts[axis]-=1
            link=np.roll(u[...,mu,:],tuple(-x for x in shifts),(0,1,2,3))
            result=multiply(result,link if step>0 else link*inverse)
            if step>0:
                shifts[axis]+=1
        assert not any(shifts)
        return result[...,0][even]
    hashes={}
    chains=[]
    for chain in range(8):
        per_draw=[]
        for draw in (16,48):
            name=f"chain{chain}_draw{draw}.f32"
            raw=(data/name).read_bytes()
            hashes[name]=sha256(raw).hexdigest()
            u=np.frombuffer(raw,dtype="<f4").reshape(SHAPE).astype(float)
            norms=np.linalg.norm(u,axis=-1,keepdims=True)
            assert np.max(abs(norms-1))<2e-6
            u/=norms
            values=[word_value(u,w) for w in words]
            assert np.max(abs(values[0]-1))<1e-12
            per_draw.append(float(np.mean(values)))
        chains.append(sum(per_draw)/len(per_draw))
    return {"beta":"2.299188","shape_tzyx":list(SHAPE[:4]),"sites_per_draw":int(even.sum()),
            "draws_per_chain":2,"chain_means":chains,"mean":float(np.mean(chains)),
            "chain_standard_error":float(np.std(chains,ddof=1)/np.sqrt(len(chains))),"sha256":hashes}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task",choices=("check","archive"),default="check",nargs="?")
    parser.add_argument("--data",type=Path,default=ROOT/"scalar/mixed_paired_cover_probe_data")
    args=parser.parse_args()
    print(json.dumps(check() if args.task=="check" else archive(args.data),indent=2,sort_keys=True))
