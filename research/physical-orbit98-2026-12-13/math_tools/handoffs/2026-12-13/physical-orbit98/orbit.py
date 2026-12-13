"""Integers and directed Taylor bounds for half-weight and forest tests."""
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial
import numpy as np


def oneleg(s,depth=24):
    v=total=F(1)
    for j in range(1,depth+1):
        v *= s*s/(4*j*(j+1))
        total += v
    z=s*s/(4*(depth+1)*(depth+2))
    assert 0 < z < 1
    return total,total+v*z/(1-z)


def forest_bound():
    out=[]
    for beta in ('2','2.299188','2.510363'):
        b=F(beta)
        l,u=oneleg(b)
        x,y=oneleg(b/2)
        low,high=x*x/u,y*y/l
        m=(high*10**12).__ceil__()
        assert F(m-1,10**12)<low<high<F(m,10**12)
        # Powers are taken only after a directed fixed-point conversion.
        q=F(m,10**12)**1727
        j=0
        while 10**j*q<1:
            j+=1
        j-=1
        assert q< F(1,10**j) and F(m-1,10**12)**1727>F(1,10**(j+1))
        out.append(dict(beta=beta,per_edge_upper_pico=m,power10_upper=-j))
    return out


def noncommutative_projection():
    # S3 acts by its 2-dimensional standard irreducible representation.
    # The displayed integer basis is not orthonormal. Products, idempotence
    # and orthogonality via exact annihilation are independent of the basis.
    perms=list(permutations(range(3)))
    vec=np.array([[1,0],[0,1],[-1,-1]],dtype=np.int64)
    matrices=[vec[list(p)][:2] for p in perms]
    assert not np.any(sum(matrices))
    assert any((a@b!=b@a).any() for a,b in product(matrices,repeat=2))
    checks=0
    for n in range(1,7):
        P={}
        for mask in range(1<<n):
            t=0
            for g in matrices:
                k=np.ones((1,1),dtype=np.int64)
                for i in range(n):
                    k=np.kron(k,g if mask>>i&1 else np.eye(2,dtype=np.int64))
                t=t+k
            P[mask]=t
            assert np.array_equal(t@t,6*t)
        all_mask=(1<<n)-1
        for i in range(n):
            for A in range(1<<n):
                if (A>>i)&1:
                    continue
                B=A+(1<<i)
                s,t=P[A]@P[all_mask^A],P[B]@P[all_mask^B]
                assert not np.any(P[A]@P[B])
                assert not np.any(s@t)
                assert np.array_equal((s+t)@(s+t),36*(s+t))
                assert np.array_equal(P[all_mask]@(s+t),6*(s+t))
                if n==2:
                    assert np.array_equal(s+t,6*P[all_mask])
                checks+=1
    return checks


def tree_test():
    # Z2 on a 3-vertex, two-edge tree. Half Boltzmann factors are integers.
    # The spatial orientation of the second half may run either way.
    nums=0
    for u in (2,3,5,7,11):
        def p(x):
            return u if x==1 else 1
        one=F((u+1)**2,2*(u*u+1))
        states=list(product((-1,1),repeat=2))
        gauge=list(product((-1,1),repeat=3))
        def cross(x,y,t):
            return p(x[0]*y[0]*t[0]*t[1])*p(x[1]*y[1]*t[1]*t[2])
        # After integrating other layers, y is Haar, the weight of x,y,t
        # is cross^2 and a further independent z is Haar. Compare the two.
        rows=[[sum(cross(x,y,t)**2 for t in gauge) for y in states] for x in states]
        assert len(set(sum(rows,[])))==1
        for sub in ((0,),(1,),(0,1)):
            pairs=[(x,y,z,t) for x,y,z,t in product(states,states,states,gauge)]
            joint={}
            for x,y,z,t in pairs:
                idx=(tuple(x[i] for i in sub),tuple(z[i] for i in sub),y,t)
                joint[idx]=joint.get(idx,0)+cross(x,y,t)**2
            denom=sum(joint.values())
            num=0
            for (x,z,y,t),v in joint.items():
                from math import isqrt
                h=v*joint[z,x,y,t]
                t0=isqrt(h)
                assert t0*t0==h
                num+=t0
                nums+=1
            assert F(num,denom)==one**len(sub)
    return nums


def loop_diagnostic():
    # The two-edge cycle has a gauge-invariant Z2 holonomy. Marginals are
    # Haar on one edge but not jointly, so (8) must retain a forest.
    records=0
    for u in (2,4,9):
        edges=list(product((-1,1),repeat=2))
        def weight(x):
            return u if x[0]*x[1]==1 else 1
        z=sum(weight(x) for x in edges)
        vals=[F(weight(x),z) for x in edges]
        assert vals[0]!=vals[1] and sum(vals[:2])==F(1,2)
        # False rule using cycle independence changes the paid moment.
        price=sum((w*u**(x.count(1)) for x,w in zip(edges,vals)),F(0))
        assert price>F((u+1)**2,4)
        records+=1
    return records


def run():
    return dict(bounds=forest_bound(),group_splits=noncommutative_projection(),
                trees=tree_test(),cycles=loop_diagnostic())


if __name__=='__main__':
    print(run())
