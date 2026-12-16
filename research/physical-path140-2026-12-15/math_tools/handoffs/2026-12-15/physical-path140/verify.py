"""Finite exact checks of TP9–16 and MT1–6 without a continuous-time simulation."""
from fractions import Fraction as Q
from itertools import product

from check import mv, dot, transpose, power


def posteriors():
    nmax=0
    hits=0
    # matrix with row sums one, symmetric. g=sum q^n T^n f exactly.
    for n in (3,4):
        T=[[Q(1,3*n)+Q(i==j)*Q(2,3) for j in range(n)] for i in range(n)]
        for q in (Q(1,2),Q(5,6)):
            def potential(f):
                m=sum(f,Q(0))/n
                g=[m/(1-q)+(x-m)/(1-2*q/3) for x in f]
                assert all(y==q*z+x for y,z,x in zip(g,mv(T,g),f))
                return g
            a=potential([8]+[0]*(n-1))
            b=potential([0,4]+[0]*(n-2))
            for k in (1,2,4):
                masses={}
                for path in product(range(n),repeat=k+1):
                    wt=a[path[0]]*a[path[-1]]
                    for x,y in zip(path,path[1:]):
                        wt*=T[x][y]
                    r=max(b[x]/a[x] for x in path)
                    masses[r]=masses.get(r,0)+wt
                    nmax+=1
                assert sum(masses.values())==dot(a,mv(power(T,k),a))
                for r in masses:
                    tail=sum(v for t,v in masses.items() if t>=r)
                    assert tail*r*q**k<=dot(a,b)
                    hits+=1
                assert sum(ax*ax*sum(w for t,w in masses.items() if t*bx>=ax)
                           for ax,bx in zip(a,b))*q**k<=dot(a,b)**2
    return nmax,hits


def interpolation():
    # the rational measures saturate the 1/x weak tail on a dyadic grid
    rows=0
    for n in range(1,34):
        a=Q(1,2**n)
        r=[a*2**i for i in range(2*n+1)]
        p=[Q(1,2**(i+1)) for i in range(2*n)]+[a*a]
        assert sum(p)==1
        for i,t in enumerate(r):
            assert t*sum(p[i:])==a
        two=sum(x*y for i,x in enumerate(p) for j,y in enumerate(p) if i+j>=2*n)
        assert two==(n+1)*a*a
        # Evaluate third event by summing the exact tail in the last coordinate.
        three=sum(x*y*Q(1,2**max(0,3*n-i-j)) for i,x in enumerate(p)
                  for j,y in enumerate(p) if 3*n-i-j<=2*n)
        assert three<=27*a*a
        rows+=1
    return rows


def meeting():
    counts=0
    for q in range(32,257):
        n=q//2
        for target in {n,q-n}:
            assert q*(Q(1,target)-Q(1,3*q//4))>=Q(1,3)
        visited=set()
        a=4
        while 8*a<=q:
            assert 2*a<=n
            b=q-a//2
            shallow=Q(1,a)-Q(1,2*a)
            deep=Q(1,q-a)-Q(1,b)
            assert shallow*deep>=Q(1,4*q*q)
            for j in range(q-a,b):
                assert j not in visited and j>n
                visited.add(j)
            counts+=1
            a*=4
    # weighted first moment of the hitting time, absorbed at either end
    nwalk=0
    for q in range(2,96):
        h=[Q(x,q) for x in range(q+1)]
        u=[v*Q(q*q-x*x,3) for x,v in enumerate(h)]
        for x in range(1,q):
            assert 2*h[x]==h[x-1]+h[x+1]
            assert 2*u[x]==u[x-1]+u[x+1]+2*h[x]
            nwalk+=1
    return counts,nwalk


def transverse():
    # Directly sum closed-path weights of two disjoint runs of r fixed slots.
    cases=0
    for m,r,c in product([3,4],[2,3],[Q(1,4),Q(2)]):
        W=[[Q(i==j)+c/m for j in range(m)] for i in range(m)]
        z=[[Q() for j in range(m)] for i in range(m)]
        for path in product(range(m),repeat=2*r):
            if len(set(path[:r]))>1 or len(set(path[r:]))>1:
                continue
            x=Q(1)
            for i in range(2*r):
                x*=W[path[i-1]][path[i]]
            z[path[0]][path[-1]]+=x
        a=z[0][1]/sum(z[0])
        assert a==(c/m)**2/((1+c/m)**2+(m-1)*(c/m)**2)
        cases+=1
    return cases


def product_masks():
    # Paired conditionals. State (i,j) is a bridge between paths with
    # all anchors i and j. The untagged state has a private code.
    rows=0
    for m,p in product(range(3,10),[Q(1,7),Q(1,3)]):
        states=[(i,j) for i in range(m) for j in range(m)]
        w=[(1-p)/m if i==j else p/(m*(m-1)) for i,j in states]
        S=[[Q((i,j)==(k,l),2)+Q((j,i)==(k,l),2)
            for k,l in states] for i,j in states]
        assert mv(transpose(S),w)==w
        out=[]
        for i in range(m):
            initial=[m*t if x==i else 0 for t,(x,_) in zip(w,states)]
            y=mv(transpose(S),initial)
            out.append([sum(z for z,(x,_) in zip(y,states) if x==j)
                        for j in range(m)])
        v=[1,-1]+[0]*(m-2)
        assert mv(out,v)==[(1-p*m/(2*(m-1)))*x for x in v]
        rows+=1
    return rows


if __name__=="__main__":
    print("TP9,14",posteriors(),"TP10,15",interpolation(),"TP16",transverse())
    print("MT2–5",meeting(),"MT6",product_masks())
