"""Exact finite transfer check of the one-path lower and conditional-tree upper bounds."""
from fractions import Fraction as Q
from itertools import product
import json

import numpy as np


def capped(c, d, m):
    if c == 0:
        return Q(0)
    phi = (c+d*d/c)/2
    return phi + (1-c)**(m-1)*(c-phi)


def enumerate_cap(c, d, m):
    prob = {-1:(c-d)/2, 0:1-c, 1:(c+d)/2}
    live = mean = Q(0)
    for seq in product(prob, repeat=m):
        other = next((z for z in seq[1:] if z), seq[0])
        sign = seq[0] if other == seq[0] else 0
        weight = Q(1)
        for z in seq:
            weight *= prob[z]
        live += weight*abs(sign)
        mean += weight*sign
    assert live == capped(c,d,m) and mean == d


def check(refresh):
    group = list(product(range(3), repeat=2))
    states = range(len(group))
    def step(p, q):
        diff = [(i-j)%3 for i,j in zip(p,q)]
        return Q(1,90) + (Q(7,10) if p==q else Q(0)) + (Q(1,20) if diff.count(0)==1 else Q(0))
    transfer = np.array([[step(p,q) for q in group] for p in group],dtype=object)
    assert all(x==1 for x in transfer.sum(axis=1))
    pos = np.full(9,Q(0)); neg = np.full(9,Q(0))
    for a,b,c in product((0,1),repeat=3):
        idx=group.index(((a+c)%3,b))
        pos[idx]+=Q(1,8); neg[idx]+=Q((-1)**(a+b+c),8)
    block=transfer@transfer
    s1=transfer@block@pos; d1=transfer@block@neg
    s2=block@s1; d2=block@d1
    f1=(s1+d1*d1/s1)/2; transported=block@f1
    f2=(transported+d2*d2/transported)/2
    # b0=1, b1=3, b2=5, and one step further to the center B=6.
    sb=transfer@s2
    w=sb@sb
    def norm_at_center(f):
        z=transfer@f
        return z@z/w
    h1=norm_at_center(transported); h2=norm_at_center(f2)
    q1=d1/s1; q2=d2/transported
    def lower(u1,u2,v):
        total=Q(0)
        for j, i, b, sig in product(states,states,states,(-1,1)):
            law=sb[b]*transfer[b,i]*block[i,j]*(s1[j]+sig*d1[j])/(2*w)
            l1=(1-u1[j]**2)/2+u1[j]*sig
            l2=(1-u2[i]**2)*l1/2+u2[i]*sig
            total+=law*(2*v[b]*l2-v[b]**2)
        return total
    v=(transfer@f2)/sb
    assert lower(q1,q2,v)==h2
    inaccurate=lower(q1/2,-q2/3,v/2)
    assert inaccurate<=h2
    def upper(m):
        total=[]
        for i in states:
            hidden=[]
            for j,sig in product(states,(-1,1)):
                weight=block[i,j]*(s1[j]+sig*d1[j])/(2*s2[i])
                leaf=(1-refresh)*sig+refresh*q1[j]
                hidden.append((weight,(1+leaf**2)/2,leaf))
            mean_c=sum(p*c for p,c,_ in hidden)
            mean_d=sum(p*d for p,_,d in hidden)
            assert mean_d==d2[i]/s2[i]
            total.append(s2[i]*sum(p*capped((1-refresh)*c+refresh*mean_c,
                                             (1-refresh)*d+refresh*mean_d,m)
                                   for p,c,d in hidden))
        return norm_at_center(np.array(total,dtype=object))
    upper2,upper4=upper(2),upper(4)
    assert h2<=upper4<=upper2<=1 and h1>=Q(1,4)
    if refresh==0: assert upper4==1
    return dict(refresh=float(refresh),true_first=float(h1),true_second=float(h2),
                true_retention=float(h2/h1), lower_inaccurate=float(inaccurate),
                upper_cap2=float(upper2), upper_cap4=float(upper4))


if __name__=="__main__":
    for c in (Q(0),Q(1,2),Q(2,3),Q(1)):
        for d in (c,0*c,-c/3):
            for m in (2,3,4,5):
                enumerate_cap(c,d,m)
    print(json.dumps([check(r) for r in (Q(0),Q(1,2),Q(1))],indent=2))
