"""Dyadic radial difference coefficients, certified tails and matched linear rows."""
from fractions import Fraction as Q
from math import prod
import sys
import json
from rational import matrix, add, sc, psd, require


def times(a,b):
    v=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j]+=x*y
    return v


def finite(d):
    coeff=[Q(1)]
    for j in range(d+1):
        for _ in range(1 if j==d else 2):
            coeff=times(coeff,[1,-Q(1,4**j)])
    return coeff


def infinite(m):
    seq=[Q(1)]
    for n in range(1,m+1):
        seq.append(-4*seq[-1]/(4**n-1))
    return times(seq,seq)[:m+1]


def tail(m):
    # Absolute Cauchy estimate on the coefficient series, with a rational tail bound.
    best=Q(8)
    for h in range(m+2):
        r=2**h
        j=h//2+4
        fac=prod((1+Q(r,4**i))**2 for i in range(j))
        u=Q(8*r,3*4**j)
        assert 0<u<1
        best=min(best,fac/((1-u)*r**(m+1)))
    return best


def coeffs(data):
    if ('d' in data)==('m' in data):
        raise ValueError('choose exactly one filter index or cutoff')
    n=data['d'] if 'd' in data else data['m']
    if type(n)!=int or not 0<=n<=96:
        raise ValueError('expected an integer in [0,96]')
    return (finite(n),Q(0)) if 'd' in data else (infinite(n),tail(n))


def row(data):
    coeff,err=coeffs(data)
    ans=dict(coeff=list(map(str,coeff)),uniform_remainder=str(err),
             shifts_square_over_T2=[4**n-1 for n in range(len(coeff))])
    if 'rows' in data:
        rows=list(map(matrix,data['rows']))
        if len(rows)!=len(coeff) or not psd(rows[0]):
            raise ValueError('invalid table length or denominator')
        A=rows[0]
        D=sc(0,A)
        for x,M in zip(coeff,rows,strict=True):
            require(A,M)
            require(A,sc(-1,M))
            D=add(D,M,x)
        lo=add(D,A,-err)
        hi=add(D,A,err)
        ans.update(lower=[[str(x) for x in z] for z in lo],
                   upper=[[str(x) for x in z] for z in hi])
        if 'eta' in data:
            ans['passes']=psd(add(lo,A,-Q(data['eta'])))
    return ans


def test():
    assert finite(1)==[1,Q(-9,4),Q(3,2),Q(-1,4)]
    assert sum(abs(x) for x in finite(1))==5
    for d in range(12):
        c=finite(d)
        assert sum(map(abs,c))<8
        for j in range(d+1):
            assert sum(v*4**(j*n) for n,v in enumerate(c))==0
            if j<d:
                assert sum(n*v*4**(j*n) for n,v in enumerate(c))==0
        for p in range(1,12):
            assert sum(v*Q(1,4**(p*n)) for n,v in enumerate(c))==prod(
                (1-Q(1,4**(p+j)))**(2 if j<d else 1) for j in range(d+1))
    c=infinite(32)
    for i in range(1,len(c)):
        assert (4**i-1)*c[i]==-8*c[i-1]+(16*c[i-2] if i>=2 else 0)
    results={}
    for m in (3,4,6,8,10,12,14,16,20):
        err=tail(m)
        assert sum(map(abs,c[m+1:]))<=err
        results[m]=dict(absolute_error=str(err),ceiling_1e32=-int((-err*10**32)//1))
    return dict(d1=row(dict(d=1)),infinite_first_9=list(map(str,infinite(8))),
                cutoff=results,checked_degrees=12)


if __name__=='__main__':
    print(json.dumps(row(json.load(sys.stdin)) if sys.argv[1:]==['row'] else test(),
                     sort_keys=True,indent=2))
