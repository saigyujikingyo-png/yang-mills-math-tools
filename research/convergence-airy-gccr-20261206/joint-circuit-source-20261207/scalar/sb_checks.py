#!/usr/bin/env python3
"""Exact finite checks for SB1--SB3. Standard library, rational tails only.

Not a Monte Carlo simulation or a continuum certificate.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from itertools import product
from math import comb, factorial
import json


def show(x, digits=30):
    with localcontext() as c:
        c.prec = digits
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def z4(x, n=240):
    x = abs(F(x)); a = s = F(1)
    for j in range(n):
        a *= x*x/F(4*(j+1)*(j+2)); s += a
    t = a*x*x/F(4*(n+1)*(n+2))
    q = x*x/F(4*(n+2)*(n+3))
    assert q < 1
    return s, s+t/(1-q)


def dz4(x, n=240):
    x=F(x); assert x>=0
    a=s=x/4
    for j in range(n):
        a *= x*x/F(4*(j+1)*(j+3)); s+=a
    t=a*x*x/F(4*(n+1)*(n+3))
    q=x*x/F(4*(n+2)*(n+4))
    assert q<1
    return s,s+t/(1-q)


def interval_ratio(a,b):
    assert b[0]>0
    return a[0]/b[1],a[1]/b[0]


def sb1():
    # An actual free Wilson link, with its six frozen staples all equal I.
    # Flip all six corrected plaquette signs: a contractible coboundary.
    data=[]
    for beta in map(F,['1/4','1/2','1','2','4']):
        m2=interval_ratio(z4(18*beta),z4(6*beta))
        assert m2[0]>1
        data.append({'beta':str(beta),'untransported_second_moment_interval':list(map(show,m2)),
                     'ratio_exact':1,'center_transported_second_moment_exact':1})
    # Exact finite-step Jarzynski identity with NONREVERSIBLE invariant kernels.
    ws=[[F(v) for v in row] for row in [[1,2,4],[3,1,2],[2,5,1],[4,3,2]]]
    kernels=[]
    for w in ws[1:]:
        p=[x/sum(w) for x in w]; eps=min(p)/3
        K=[[F(0) for _ in p] for _ in p]
        for i in range(3):
            K[i][i]=1-eps/p[i];K[i][(i+1)%3]=eps/p[i]
        assert all(sum(p[i]*K[i][j] for i in range(3))==p[j] for j in range(3))
        assert p[0]*K[0][1]!=p[1]*K[1][0]
        kernels.append(K)
    total=F(0)
    for path in product(range(3), repeat=4):
        prob=ws[0][path[0]]/sum(ws[0]); weight=F(1)
        for j in range(1,4):
            prob*=kernels[j-1][path[j-1]][path[j]]
            weight*=ws[j][path[j-1]]/ws[j-1][path[j-1]]
        total+=prob*weight
    assert total==sum(ws[-1])/sum(ws[0])==F(9,7)
    return {'actual_star':data,'nonreversible_81_paths_exact_ratio':str(total)}


def sb2():
    data=[]
    for beta in map(F,['1/4','1/2','1','2']):
        z2,z_4,z6=z4(2*beta),z4(4*beta),z4(6*beta)
        # w0=e^(6 beta x), w1=e^(4 beta x), c=1.
        # cosh(5y)/cosh(y)=2cosh(4y)-2cosh(2y)+1.
        n=(z_4[0]-z2[1]+F(1,2), z_4[1]-z2[0]+F(1,2))
        assert n[0]>0
        A=interval_ratio(n,z6); B=interval_ratio(n,z_4)
        bracket=(A[0]/B[1], A[1]/B[0]); truth=interval_ratio(z_4,z6)
        assert bracket[0]<=truth[0]<=truth[1]<=bracket[1]
        assert bracket[1]-bracket[0]<F(1,10**35)
        # A common positive plaquette source is not center-cochain invariant.
        ep=F(1,2); dz=dz4(6*beta)
        plus=(z6[0]+ep*dz[0],z6[1]+ep*dz[1])
        minus=(z6[0]-ep*dz[1],z6[1]-ep*dz[0])
        source_ratio=interval_ratio(minus,plus)
        assert source_ratio[1]<1
        data.append({'beta':str(beta),'A_c1':list(map(show,A)),'B_c1':list(map(show,B)),
                     'Z1_over_Z0_interval':list(map(show,bracket)),
                     'full_flip_noninvariant_source_ratio':list(map(show,source_ratio))})
    # Exact rational conditional integration, arbitrary scalar multipliers.
    checked=0
    for k in range(1,129):
        w0=[[F((k+3*i+5*j)%19+1) for j in range(3)] for i in range(4)]
        w1=[[F((2*k+7*i+3*j)%23+1)*F(k+1,7) for j in range(3)] for i in range(4)]
        f0=list(map(sum,w0));f1=list(map(sum,w1));Z0=sum(f0);Z1=sum(f1)
        c=F(k+2,11)
        A=sum(f0[i]/Z0*f1[i]/(c*f0[i]+f1[i]) for i in range(4))
        B=sum(f1[i]/Z1*c*f0[i]/(c*f0[i]+f1[i]) for i in range(4))
        assert c*A/B==Z1/Z0
        raw=sum(w1[i][j]**2/w0[i][j] for i in range(4) for j in range(3))/Z0
        rb=sum(f1[i]**2/f0[i] for i in range(4))/Z0
        assert rb<=raw
        checked+=1
    return {'actual_star_bounded_bridge':data,'finite_conditional_bridge_checks':checked}


def haar_even(k):
    return F(comb(2*k,k), (k+1)*4**k)


def tilted_even_upper(r,k,n=50):
    # E_Haar[w^(2k) exp(rw)] / Z4(r), both positive series.
    r=F(r); a=haar_even(k);s=a
    for j in range(n):
        a*=r*r/F((2*j+1)*(2*j+2))*haar_even(j+k+1)/haar_even(j+k)
        s+=a
    first=a*r*r/F((2*n+1)*(2*n+2))*haar_even(n+k+1)/haar_even(n+k)
    q=r*r/F((2*n+3)*(2*n+4))
    assert q<1
    return (s+first/(1-q))/z4(r)[0]


def sb3():
    beta=F(1,4);xi4=F(161,1000)
    m4=beta**4*tilted_even_upper(6*beta,2)
    assert m4<xi4**4  # tanh(beta |w|) <= beta |w|.
    n=64;q=5*xi4
    R=F(4*n*n,5)*q**n/(1-q)
    assert R<F(16,1000)
    assert (2*R)**n<F(1,10**96)
    # Even finite graph with parallel bonds; enumerate ALL parities and verify
    # a conservative first-moment witness bound and all integer powers 1..4.
    edges=[(0,1),(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)]
    circuits=[]
    for mask in range(1,1<<len(edges)):
        deg=[0]*4;adj=[[] for _ in range(4)]
        for j,(a,b) in enumerate(edges):
            if mask>>j&1: deg[a]+=1;deg[b]+=1;adj[a].append(b);adj[b].append(a)
        used=[v for v in range(4) if deg[v]]
        if not used or any(deg[v]!=2 for v in used):continue
        seen={used[0]};todo=list(seen)
        while todo:
            for v in adj[todo.pop()]:
                if v not in seen:seen.add(v);todo.append(v)
        if len(seen)==len(used):circuits.append(mask)
    checks=0; overlapping=0
    for seed in range(64):
        t=[F((3*seed+7*j)%8+1,20) for j in range(len(edges))]
        labels=[((seed>>j)&1,((seed*13+5)>>j)&1) for j in range(len(edges))]
        M={(a,b):F(0) for a,b in product(range(2),repeat=2)}
        def wt(mask):
            ans=F(1)
            for j in range(len(edges)):
                if mask>>j&1:ans*=t[j]
            return ans
        def parity(mask):
            a=b=0
            for j in range(len(edges)):
                if mask>>j&1:a^=labels[j][0];b^=labels[j][1]
            return a,b
        for mask in range(1<<len(edges)):
            d=[0]*4
            for j,(a,b) in enumerate(edges):
                if mask>>j&1:d[a]^=1;d[b]^=1
            if not any(d):M[parity(mask)]+=wt(mask)
        S=sum(wt(C) for C in circuits if parity(C)[1])
        ratio=M[0,1]/M[0,0]
        assert ratio<=4*S
        for p in range(1,5):assert ratio**p<=(4*S)**p;checks+=1
        Cs=[C for C in circuits if parity(C)[1]]
        for C in Cs:
            for D in Cs:
                # multiplicity MUST be preserved; union is a looser product.
                assert wt(C)*wt(D)==wt(C|D)*wt(C&D)
                overlapping+=bool(C&D)
    T=[[F(3,4),F(1,4)],[F(1,4),F(3,4)]]; signs=[1,-1]
    masses=[]; split_masses=[]
    for parity in [1,-1]:
        TP=[[F(1,2) if parity==1 else F(signs[i]*signs[j],4)
             for j in range(2)] for i in range(2)]
        masses.append(sum((1+F(signs[i]*signs[j],2))*T[i][j]*TP[j][i]
                          for i,j in product(range(2),repeat=2)))
        split_masses.append(sum((1+F(signs[i]*signs[j],2))*TP[i][j]*TP[j][i]
                                for i,j in product(range(2),repeat=2)))
    assert masses[1]/masses[0]==F(2,5)
    assert split_masses[1]/split_masses[0]==F(1,4)
    return {'beta':str(beta),'xi4_rational_upper':str(xi4),
            'xi4_fourth_power_upper_check':show(m4),'geometry':[n]*4,
            'slab_L2_upper':show(R),'augmented_parity_second_moment_upper':show(R**(2*n)),
            'source_L2_cost_allowed':f'2^{n}',
            'source_weighted_parity_upper':show((2*R)**n),
            'exact_graph_power_checks':checks,'overlap_multiplicity_cases':overlapping,
            'source_projector_countercontrol':{'single_projector_ratio':str(masses[1]/masses[0]),
                                               'redistributed_literal_source_ratio':str(split_masses[1]/split_masses[0])},
            'sampling_claim':'No MCMC run, independence bound or physical RG claim.'}


if __name__=='__main__':
    print(json.dumps({'SB1':sb1(),'SB2':sb2(),'SB3':sb3()},indent=2))
