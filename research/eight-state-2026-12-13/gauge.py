"""An exact Z2 gauge comparison. Three-dimensional 2 x 2 x 4 ordinary Wilson circle."""
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
from axis import need, show, gates, trials
import json

# The 8 spatial edge bits are named 2*position+direction, and shifts in position are XOR.
def bits(seq):
    return sum(1<<i for i in seq)


def shift(z,axis=1):
    return bits(e^(axis<<1) for e in range(8) if (z>>e)&1)


def plane():
    gauge=[bits(e for e in range(8) if (g>>(e//2)^g>>((e//2)^(1<<(e%2))))&1)
           for g in range(0,16,2)]
    chords=(2,3,5,6,7) # Tree edges 0,1,4
    reps=[bits(e for i,e in enumerate(chords) if (s>>i)&1) for s in range(32)]
    orbit={x^g:i for i,x in enumerate(reps) for g in gauge}
    need(len(orbit)==256,"tree quotient")
    masks=[bits((2*x,2*x+1,2*(x^1)+1,2*(x^2))) for x in range(4)]
    positive=[sum((v&m).bit_count()%2==0 for m in masks) for v in reps]
    need(all(w%2==0 for w in positive),"split magnetic plaquettes")
    return gauge,reps,orbit,positive


@lru_cache(None)
def exact(y):
    need(type(y) is int and y>=2,"coupling")
    gauge,reps,orbit,positive=plane()
    mag=[y**(w//2) for w in positive]
    joint=[sum(y**(8-(g^v).bit_count()) for g in gauge) for v in reps]
    T=[[mag[i]*mag[j]*joint[i^j] for j in range(32)] for i in range(32)]
    K=[[sum(x*y for x,y in zip(a,b)) for a in T] for b in T]
    Z=sum(k*k for row in K for k in row)
    endpoint=Counter()
    aff=Q(0)
    for i,row in enumerate(K):
        for j,k in enumerate(row):
            changed=row[orbit[shift(reps[j])]]
            endpoint[min(Q(1),Q(changed**2,k**2))]+=Q(k*k,Z)
            aff+=Q(k*changed,Z)
            for axis in (1,2):
                a,b=(orbit[shift(reps[h],axis)] for h in (i,j))
                need(K[a][b]==k,"simultaneous translation")
    # Gauge both links touching each Y vertex in time to +1. A,B are its two neighbors.
    # The rest of the circle is the opposite two-step kernel K in A,B's orbit coordinates.
    chord=range(256)
    middle=[[mag[i]*mag[j]*K[i][j] for j in range(32)] for i in range(32)]
    outside=[[middle[orbit[a]][orbit[b]] for b in chord] for a in chord]
    ways=Counter(g^shift(g) for g in gauge)
    powers=[y**k for k in range(17)]
    histogram=[0]*33
    for i,v in enumerate(reps):
        base=[8-(v^a).bit_count() for a in chord]
        for gd,mult in ways.items():
            changed=shift(v)^gd
            diff=[8-(changed^a).bit_count()-base[a] for a in chord]
            multiplier=mult*mag[i]**2
            for a in chord:
                far=outside[a]
                plus=diff[a]+16
                power=base[a]
                for b in chord:
                    histogram[plus+diff[b]]+=multiplier*far[b]*powers[power+base[b]]
    need(sum(histogram)==len(gauge)*Z,"raw and integrated normalization")
    for k in range(1,17):
        need(histogram[-k+16]==histogram[k+16]*y**k,"reverse proposal")
    raw=Counter()
    for k,w in enumerate(histogram):
        if w:
            raw[Q(1,y**max(0,16-k))]+=Q(w,len(gauge)*Z)
    root_h,_,root_lower,root_a=gates(raw)
    end_h,_,end_lower,end_a=gates(endpoint)
    need(root_h<end_h<=aff<=1,"data processing for overlap")
    need(root_lower<=end_h and end_lower<=end_h and max(root_a,end_a)<=aff,"three moves")
    return dict(y=y,states=32,time=4,Z=str(Z),raw_exponent_weights=list(map(str,histogram)),
                raw_mean=str(root_h),endpoint_mean=str(end_h),true_affinity=str(aff),
                raw_score_lower=show(root_lower),endpoint_score_lower=show(end_lower),
                raw_count_test=[trials(raw,n) for n in (1,2,8,16)],
                endpoint_count_test=[trials(endpoint,n) for n in (1,2,8)])


if __name__=="__main__":
    print(json.dumps([exact(y) for y in (2,3,5,10)],indent=2,sort_keys=True))
