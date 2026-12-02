"""Glue both archived source Gram blocks to all six translated right legs at the same reflection."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache

from gram import PERIODS, half_pair, in_half, links, read_gzip, reduced


def legs():
    paths=[(-4,)*i+(-4,3,4,-3)+(4,)*i for i in range(6)]
    for data in read_gzip("shared_dictionary_certificate.json.gz"):
        group=data["source_common_right_block"]
        src=group["common_right_path"][2]
        axes={i:i for i in range(1,5)}
        axes[abs(src)],axes[3]=3*(1 if src>0 else -1),abs(src)
        def orient(path):
            return tuple(axes[abs(v)]*(1 if v>0 else -1) for v in path)
        assert orient(group["common_right_path"])==paths[1]
        paths.extend(orient(t["left_path"]) for t in group["six_target_legs"])
    assert len(set(paths))==18 and all(in_half(x,4,-1) for x in paths)
    return paths


@cache
def spin_moment(times,channel):
    # Positive symmetric transfer on +/- central spatial links, independently on each spatial bond.
    # Use a common integer normalization of the matrix, which cancels in the normalized trace.
    a,b,c=40,10,20+channel
    def trace(marked):
        v,w,x,y=1,0,0,1
        for t in range(12):
            sign=-1 if t in marked else 1
            v,w,x,y=v*a+w*sign*b,v*b+w*sign*c,x*a+y*sign*b,x*b+y*sign*c
        return v+y
    return F(trace(times),trace(()))


@cache
def components(word):
    # Every factor has its own exact, translation- and reflection-invariant torus law.
    parity=set()
    for e in links(word,PERIODS):
        parity.symmetric_difference_update((e,))
    spatial=defaultdict(set)
    vertices=set()
    for point,axis in parity:
        if axis==3:
            continue
        spatial[point[:3],axis].add(point[3])
        end=list(point)
        end[axis]=(end[axis]+1)%PERIODS[axis]
        vertices.symmetric_difference_update((point,tuple(end)))
    mark=F(0)
    for j in range(1,7):
        v=F(1)
        for times in spatial.values():
            v*=spin_moment(tuple(sorted(times)),j)
        mark+=v/6
    return F(4,5)**len(parity),F(8,9)**len(parity),mark,F(int(not vertices))


def auxiliary(p):
    spatial=reduced((1,2,-1,-2))
    temporal=reduced((1,4,-1,-4))
    a,b,t,_=components(temporal)
    _,_,s,_=components(spatial)
    chain=F(1,32)
    flat=chain*(t-s)
    total=1-chain-flat
    high=(p-chain*t-total*a)/(b-a)
    weights=(total-high,high,chain,flat)
    assert min(weights)>0 and sum(weights)==1
    def value(word):
        return sum(q*w for q,w in zip(weights,components(word)))
    assert value(spatial)==value(temporal)==p and value(())==1
    return value


def joined_geometry():
    labels=legs()
    gram=[[half_pair(a,b,4) for b in labels] for a in labels]
    # This collision removes a crossing entry using only old columns.
    assert gram[0][6]==gram[1][8]
    return gram


def old_point_cut(p):
    """Norm squares of M0-C+t P0 and M2-C-t C expose a missing joint-PSD condition."""
    u=lambda n:p*p+sum(F(k,7)**n for k in range(1,7))/192
    t=F(1,128)
    assert u(1)-u(2)==F(1,168)
    return t*t*(u(0)+u(2))-2*t*(u(1)-u(2))


def separator(gram,value,t=F(1,128)):
    """Use only previously named coordinates after the literal cross-word collision."""
    def at(i,j):
        return value(gram[i][j])
    assert gram[0][6]==gram[1][8]
    norm0=at(6,6)-2*at(6,1)+at(1,1)
    norm2=at(8,8)-2*at(8,1)+at(1,1)
    return norm0+norm2-2*t*(at(0,1)-at(1,1))+t*t*(at(0,0)+at(1,1))


if __name__ == "__main__":
    names = legs()
    inner = {w for row in joined_geometry() for w in row}
    full = {half_pair(a,b,4) for a in [(),*names] for b in [(),*names]}
    extra = {(), reduced((1,4,-1,-4)), reduced((1,2,-1,-2))}
    assert len(inner) == 83 and full-inner == extra and len(full) == 86
    print(f"18-leg subblock: {len(inner)} words; complete 19-leg Gram: {len(full)} words")
