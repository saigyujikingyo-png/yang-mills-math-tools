"""Enclosures for the two-circle lift test and the ten-box iteration. Fractions in, intervals out."""
import argparse
import json
from math import isqrt
from fractions import Fraction as Q
from itertools import product, combinations, combinations_with_replacement, permutations
from random import Random
from twist import root_unit, decimal, require


def peak(p):
    require(0<p<=1,"purity")
    n=int(1/p)
    x=((n+1)*p-1)/n
    maybe=Q(isqrt(x.numerator),isqrt(x.denominator))
    lower=maybe if maybe**2==x else root_unit(x,2,100)[0]
    return max(p,(1+lower)/(n+1))


def cool_one(K,p,r,m,refine=True):
    require(K>=1 and 0<p<=1 and 0<=r<=1 and m>=2 and type(m) is int,"inputs")
    a=peak(p) if refine else p
    eta=K*r/a-1
    if eta<0:
        raise ValueError("incompatible lower bound on purity or upper bound on zero probability")
    if eta>=1:
        return {'passed':False,'rate_311':False,'reason':'vacuum tail certificate >= 1','eta_up':decimal(eta,True)}
    z=eta**(m//2)
    if m%2:
        z*=root_unit(eta,2,100)[1]
    cap=1/(1+z)**2
    return {'K':K,'m':m,'p_lower':str(p),'zero_upper':str(r),
            'peak_down':decimal(a),'eta_up':decimal(eta,True),
            'dual_purity_down':decimal(cap),'passed':cap>=Q(9371,10000),
            'rate_311':m>=4 and 4096*eta**m<=1}


def auxiliary(K,p,u,m):
    require(0<p<=1 and 0<=u<=1 and type(m) is int and m>=2,"auxiliary")
    return min(Q(1),(1+(K*K-1)*u**m/p**(m-1))/(K*K))


def V(K,z):
    return K*(z+(K-1)*z*z)**2/(2*(1-z)**2)


def U(K,z):
    return K*z*z/(1-z)


def expand(K,z):
    v=V(K,z)
    require(K*z<=1-z and v<1,"stage outside proof")
    return (2*z+2*(K-1)*z*z+v)/(1-v)


def ten(K,z):
    require(K>=8 and 0<=K*z<=Q(2,25),"bootstrap")
    steps=[max(U(K,z),V(K,z))]
    require(K*steps[0]<=Q(1011,1000)*(K*z)**2,"cool")
    for j in range(3):
        old=steps[-1]
        require(K*old<=Q(1,25),"extension")
        val=expand(K,old)
        require(val<=(2+3*K*old)*old,"affine")
        steps.append(val)
    require(steps[-1]<=10*K*z*z,"contraction")
    return {'K':K,'epsilon':str(z),'stage_upper':[decimal(x,True) for x in steps],
            'next_upper':decimal(10*K*z*z,True),'rate_base':str(10*K*z)}


def shape_walk():
    # Each tuple lists time first. A reversal to time 1 uses the remaining three axes as they stand.
    start=set(combinations_with_replacement((1,2,4),3))
    done=set(combinations_with_replacement((1,2),3))
    moves=[]
    def need_all(shape,known):
        for j in range(4):
            require(tuple(sorted(shape[:j]+shape[j+1:])) in known,"missing rectangle")
    for x in done:
        need_all((1,)+tuple(2*j for j in x),start)
    for j in range(1,4):
        layer={x for x in start if x.count(4)==j}
        for q in sorted(layer):
            y,z=q[:2]
            for shape in ((1,2,y,z),(2,2,y,z),(1,1,y,z),(2,1,y,z)):
                need_all(shape,done)
            require((1,y,z) in done,"new-axis reading")
            moves.append(list(q))
            # Algebraic denominator audit with six distinct formal corner evaluations.
            Z=lambda a,b: Q(137+31*a+7*b+a*b+11*y+13*z,101)
            p=lambda a,b: 8*Z(2*a,b)/Z(a,b)**2
            r=lambda a,b: 8*Z(a,2*b)/Z(a,b)**2
            require(p(1,4)==p(1,2)**2*r(2,2)/r(1,2)**2,"cross ratio")
        done|=layer
    require(done==start and len(start)==10,"all ten shapes")
    return moves


def sign(mask,x):
    return 1-2*((mask&x).bit_count()%2)


def fourier():
    # Six-cycle laws with simultaneous integer heat spectra on all four axes.
    # Superposition of uniform and delta_0, each with positive integral coefficient in Z/8.
    pairs=list(combinations(range(4),2))
    witnesses=0
    for axis in range(4):
        moving=sum(1<<j for j,p in enumerate(pairs) if axis in p)
        for chi in range(1,64):
            if not (chi & moving):
                continue
            for A,B in [(1,0),(3,1),(20,1),(0,1)]:
                mass=[A+64*B*(w==0) for w in range(64)]
                marg=[]
                for d in range(64):
                    if d&moving:
                        continue
                    parts=sum(mass[w]*sign(chi&moving,w) for w in range(64) if w&~moving==d)
                    require(parts>=0 and parts%8==0,'conditional charge')
                    marg.append(parts)
                value=sum(mass[w]*sign(chi,w) for w in range(64))
                require(abs(value)<=sum(marg),'mixed charge')
                witnesses+=1
    require(all(any((n>>i)&1 and j in pairs[i] for i in range(6) for j in (1,2,3))
                for n in range(1,64)),"long-axis incidence")
    return witnesses


def spectral():
    rng=Random(8715)
    counts=0
    for K in (8,27,64):
        for j in range(60):
            rows=[[rng.randrange(80,120)]+[rng.randrange(1,8) for k in range(rng.randrange(4))]
                  for m in range(K)]
            total=sum(map(sum,rows))
            masses=[Q(sum(row),total) for row in rows]
            a=[Q(i,total) for row in rows for i in row]
            p=K*sum(x*x for x in a)
            E=K*sum(x*x for x in masses)-1
            dd=[Q(sum(row)**2-sum(i*i for i in row),total**2) for row in rows]
            require(1+E-p==K*sum(dd),"different labels")
            p2=K**3*sum(x**4 for x in a)/(p*p)
            require(1-p2<=K*(1+E-p)**2/(2*p*p),'cooling')
            require(peak(p/K)<=max(a),'peak inverse')
            counts+=1
    return counts


def report():
    require(Q(1,2)*(Q(108,99))**2<=Q(3,5),'V envelope')
    require(Q(1011,1000)*Q(2,25)**2*Q(212,100)**2<Q(1,25),'stage cap')
    require(Q(1011,1000)*Q(212,100)**3<10,'closed')
    require(Q(2304,2353)**2>Q(958,1000),'one')
    p=Q(3,25)
    r=Q(11,640)
    aux=auxiliary(8,p,Q(1,25),4)
    require(64*aux==1+Q(7,75) and aux<=r,'two shapes')
    direct=cool_one(8,p,r,4,False)
    require(direct['passed'] and cool_one(8,p,r,4)['rate_311'],'ordinary plus lift')
    require(cool_one(8,Q(1,10),r,9)['rate_311'],'ninefold')
    require(cool_one(8,Q(3,32),Q(9,512),12)['rate_311'],'twelvefold')
    require(not cool_one(8,Q(1,8),Q(1),4)['passed'],'identical ordinary data')
    return {'direct':direct,'fill_to_cap':cool_one(8,p,r,4),
            'additional_box':cool_one(8,p,aux,4,False),
            'ten_shapes':[ten(k,Q(2,25*k)) for k in (8,27,64,125)],
            'stages':shape_walk(),'mixed_fourier':fourier(),'sector_spectra':spectral()}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--K',type=int,default=8)
    p.add_argument('--m',type=int,default=4)
    p.add_argument('--purity',type=Q)
    p.add_argument('--zero',type=Q)
    p.add_argument('--aux-purity',type=Q)
    p.add_argument('--electric',type=Q)
    p.add_argument('--ten',type=Q)
    a=p.parse_args()
    if a.ten is not None:
        data=ten(a.K,a.ten)
    elif a.purity is not None:
        if a.zero is not None:
            r=a.zero
        elif a.aux_purity is not None and a.electric is not None:
            r=auxiliary(a.K,a.aux_purity,a.electric,a.m)
        else:
            p.error("need --zero or both --aux-purity and --electric")
        data=cool_one(a.K,a.purity,r,a.m)
    else:
        data=report()
    print(json.dumps(data,indent=2,sort_keys=True))
