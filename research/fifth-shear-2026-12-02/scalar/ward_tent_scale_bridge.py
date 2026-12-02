"""Sharp dyadic retention on two fixed tents, and folded thermal moment controls."""
from fractions import Fraction as F
from math import ceil, floor, isqrt

from .ir_fifth_chains import ARCHIVE, interval


A,C = F(1,128),F(1,7)
GAMMA = (1-A)/(1-C)
EXPONENT = 5


def hat(x,t):
    return max(0,(x-t)/(1-t))


def sharp_budget():
    grid=10**15
    z2=C*C-A
    k=isqrt((grid**2*z2).__floor__())
    lo,hi=C+F(k,grid),C+F(k+1,grid)
    assert (lo-C)**2 <= z2 < (hi-C)**2
    return GAMMA/(64*hi),GAMMA/(64*lo)


def interpolate(nodes, target, length):
    kernel=lambda x,i:(x**i+x**(length-i))/(1+x**length)
    matrix=[[kernel(x,i) for x in nodes]+[target[i]] for i in range(3)]
    for k in range(3):
        pivot=matrix[k][k]
        assert pivot
        matrix[k]=[v/pivot for v in matrix[k]]
        for i in range(3):
            if i!=k:
                factor=matrix[i][k]
                matrix[i]=[a-factor*b for a,b in zip(matrix[i],matrix[k])]
    weights=[row[-1] for row in matrix]
    assert min(weights)>0
    for i in range(3):
        assert sum(w*kernel(x,i) for w,x in zip(weights,nodes))==target[i]
    return weights


def model_interval(nodes,weights,dl,du):
    return [sum(w*(hat(x,C)-d*hat(x,A)) for w,x in zip(weights,nodes)) for d in (du,dl)]


def same_source_test(archive, minus, plus, dl, du):
    tail = F(7,10)
    spectrum = (F(1),tail,*minus,*plus)
    spectator = F(41,50)
    z = lambda n: sum(x**n for x in spectrum)
    full_z = lambda n: (1+spectator**n)*z(n)
    u8,u24 = (full_z(2*n)/full_z(n)**2 for n in (8,24))
    assert F(59146,100000)<u8<F(73570,100000) and F(95,100)<u24<1
    print("common heat purities",float(u8),float(u24))
    for nodes,sign in ((minus,-1),(plus,1)):
        p = interpolate(nodes,[F(1),F(4,125),F(1,500)],20)
        g = [w/((1-x)**2*(1+x**20)) for w,x in zip(p,nodes)]
        high = F(1,18000)
        scale = (F(1,50)-high)/sum(g)
        g = [scale*w for w in g] + [high]
        assert sum(g)==F(1,50)
        xs = (*nodes,tail)
        def w(n,k):
            return sum(a*(x**(k-1)+x**(n-1-k)) for x,a in zip(xs,g))/z(n)
        def cvac(v):
            return sum(a*x**v*(1-x)**2 for x,a in zip(xs,g))
        def circle(n,v):
            return w(n,v+1)-2*w(n,v+2)+w(n,v+3)
        for n in (24,48):
            chains=archive[f"circle{n}"].mean(axis=1)
            for i,v in enumerate((1,2,3,5,9)):
                prediction=circle(n,v)
                low,up=interval(chains[:,17+i],10)["interval"]
                assert F(ceil(low*10**12),10**12)<prediction<F(floor(up*10**12),10**12)
        h6=w(12,6)-F(184528125,111889600832)*w(12,1)
        assert h6 < -F(991,10**8) and w(12,6)<F(2492063,10**11)
        weights=[v*(1-x)**2/cvac(0) for x,v in zip(xs,g)]
        slope=GAMMA**-5/(1-A)
        upper48=circle(48,2)/(4*C*(1-C))-slope*(circle(48,1)-A*circle(48,0))
        assert upper48+F(2,25)*slope*circle(24,1) < -F(535556,10**10)
        assert circle(48,0) < F(1955094,10**8) and cvac(1)>F(49873955,10**11)
        assert cvac(2)/cvac(1)>F(148620,10**7)
        for s,bound in ((1,F(165649,10**7)),(2,F(972499,10**9)),(4,F(301155,10**12))):
            assert cvac(1+s)**2/(cvac(1)*cvac(1+2*s))>bound
        fast1=sum(v*(1-x)**2*x for x,v in zip(xs,g) if x<F(5,9))/cvac(1)
        low_mass=sum(v for x,v in zip(xs,weights) if A<x<F(238925,10**6))
        assert fast1>F(9341,10000) and low_mass>F(4182,100000)
        strong=model_interval(xs,weights,GAMMA**-5,GAMMA**-5)[0]
        assert strong < -F(2739,10**6)
        lo,hi=model_interval(xs,weights,dl,du)
        assert (hi<0 if sign<0 else lo>0)
        print("common B and spectrum, rotation",sign,"H6",float(h6),"fast1",float(fast1),
              "strong",float(strong),"dyadic",float(lo),float(hi))


def main():
    import numpy as np
    dl,du=sharp_budget()
    assert F(709040939,10**10)<dl<=du<F(709040941,10**10)
    dstrong=GAMMA**(-EXPONENT)
    assert GAMMA==F(889,768)
    k=7
    for j in range(120):
        k_next=(GAMMA*k).__floor__()
        assert k<k_next<=GAMMA*k
        assert k>=GAMMA**j*(7-1/(GAMMA-1))+1/(GAMMA-1)
        k=k_next
    nodes_minus=(F(1,1000),F(1,20),F(3,40))
    nodes_plus=(F(1,64),F(1,32),F(1,4))
    with np.load(ARCHIVE,allow_pickle=False) as archive:
        for n in (24,48):
            means=archive[f"circle{n}"].mean(axis=1)
            c0=means[:,6]-2*means[:,7]+means[:,8]
            c1,c2=means[:,17],means[:,18]
            upper=(c2/(4*float(C*(1-C)))-float(dstrong/(1-A))*(c1-float(A)*c0))
            print(n,"strong upper",interval(upper)["mean"],interval(upper)["standard_error"])
            target=[F(1)]+[F(round(10**6*v.mean()/c0.mean()),10**6) for v in (c1,c2)]
            for nodes,sign in ((nodes_minus,-1),(nodes_plus,1)):
                weights=interpolate(nodes,target,n-4)
                lo,hi=model_interval(nodes,weights,dl,du)
                assert (hi<0 if sign<0 else lo>0)
                print(n,"moments",target[1:],"dyadic sign",sign,"normalized row",float(lo),float(hi))
        same_source_test(archive,nodes_minus,nodes_plus,dl,du)
    print("dyadic critical budget",float(dl),float(du))


if __name__=="__main__":
    main()
