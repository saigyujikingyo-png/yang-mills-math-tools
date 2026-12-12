"""Exact ordered disjoint repeated-pair moments within one electric cover."""
from functools import lru_cache
from collections import Counter
from itertools import permutations
from math import comb,factorial
from four import marked
from pairs import orbits,change_sign
from triple import classes
from budgets import MASKS,repeat
from time import monotonic


@lru_cache(None)
def expansion(signature):
    terms=Counter()
    flat=tuple(k for k,m in enumerate(signature) for _ in range(m))
    for p in permutations(range(len(flat))):
        left=set(p)
        pieces=[]
        while left:
            j=min(left)
            circle=[]
            while j in left:
                left.remove(j)
                circle.append(flat[j])
                j=p[j]
            words=(tuple(circle),tuple(reversed(circle)))
            pieces.append(min(c[k:]+c[:k] for c in words for k in range(len(c))))
        terms[tuple(sorted(pieces))]+=1
    assert sum(terms.values())==factorial(len(flat))
    return tuple(terms.items())


def signed(nu,limit):
    N,unsigned,bits,low,half,bias,mask,Z,matrix,mul,trace=marked(nu,limit,6)
    @lru_cache(None)
    def poly(d):
        return sum(sum(Z[j]*comb(i-j+d-1,d-1) for j in range(i+1))<<(i*bits) for i in range(N))
    @lru_cache(20000)
    def path(word):
        if len(word)==2:return matrix(*word)
        return mul(path(word[:-1]),matrix(*word[-2:]))
    @lru_cache(10000)
    def factor(word):
        if len(word)==1:
            m=matrix(word[0],word[0])
            return 2*(m[0]+m[3])
        return 2*trace(path(word),matrix(word[-1],word[0]))
    def decode(raw,d):
        num=((raw&mask)*poly(d))+bias
        seq=[((num>>(j*bits))&low)-half for j in range(N)]
        assert all(abs(x)<=(2*j)**d*unsigned[j] for j,x in enumerate(seq))
        return seq
    def raw(tags,pattern):
        return sum(c*prodword(tags,key) for key,c in expansion(pattern))
    def prodword(tags,key):
        y=1
        for word in key:
            y=(y*factor(tuple(tags[i] for i in word)))&mask
        return y
    total=[]
    for k in range(1,4):
        val=64*sum(raw((a,),(2*k,)) for a in range(3))
        if k==2:
            val+=2*sum(mult*raw(pair,(2,2)) for pair,mult in orbits(nu)[1].items())
        if k==3:
            val+=3*sum(mult*(raw(pair,(4,2))+raw(pair,(2,4))) for pair,mult in orbits(nu)[1].items())
            val+=6*sum(mult*raw(tags,(2,2,2)) for tags,mult in classes(nu).items())
        result=decode(val,2*k)
        total.append(result)
    assert total[1][4]==240*10*48 and total[2][4]==240*10*192
    return total


@lru_cache(None)
def repeated(limit):
    values={nu:signed(nu,limit) for nu in MASKS}
    allvals=[values[(1<<nu.bit_count())-1] for nu in range(8)]
    out={}
    for h in MASKS:
        sums=[]
        for k in range(3):
            rows=[]
            for i in range(limit//2+1):
                v=sum(change_sign(nu,h)*data[k][i] for nu,data in enumerate(allvals))
                assert v>=0 and v%8==0
                if k==0:assert v//8==repeat(h)[i][0]
                rows.append(v//8)
            sums.append(rows)
        out[h]=sums
    return out


if __name__=='__main__':
    start=monotonic()
    for nu in MASKS:
        seq=signed(nu,32)
        print(nu,[row[4] for row in seq],round(monotonic()-start,2))
