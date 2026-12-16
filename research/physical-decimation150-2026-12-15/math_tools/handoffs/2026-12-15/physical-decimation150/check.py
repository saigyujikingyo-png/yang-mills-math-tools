"""Independent finite checks for DC. No fine lattice gauge samples."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, combinations
from math import exp, log, sqrt, isclose, ceil
from pathlib import Path
from random import Random
import re


def wall_trees():
    # For an intersected cyclic box the vertices with a cut coordinate
    # are connected if the box has at least two axial cuts or at most
    # one cut value. Count by exhaustive residues and check disjoint arms.
    checked = groups = 0
    for d in range(2, 17):
        for k in range(1, 9):
            N = d*k
            H = (N-1).bit_length()
            for i in range(H+1):
                n = 1 << i
                starts = [N*l//n for l in range(n+1)]
                lengths = [b-a for a,b in zip(starts,starts[1:])]
                assert max(lengths)-min(lengths) <= 1
                assert max(lengths) <= 1 << (H-i)
                if i < H-1:
                    assert min(lengths) >= 1 << (H-i-1)
                counts = {sum((j+r)%d==0 for j in range(l))
                          for l in set(lengths) for r in range(d)}
                assert not (0 in counts and max(counts)>1)
                if i:
                    assert starts[::2] == [N*l//(n//2) for l in range(n//2+1)]
                checked += 1
    for d in (2,3,4,5):
        for x in product(range(d),repeat=4):
            for i,j in combinations(range(4),2):
                def step(y,a):
                    return tuple(t+(a==b) for b,t in enumerate(y))
                links = [(x,step(x,i)),(x,step(x,j)),
                         (step(x,j),step(step(x,j),i)),
                         (step(x,i),step(step(x,i),j))]
                rooms = set()
                for a,b in links:
                    if not any(s==t and s%d==0 for s,t in zip(a,b)):
                        rooms.add(tuple((s+t)//(2*d) for s,t in zip(a,b)))
                assert len(rooms)<=1
                groups += 1
    return checked, groups


def qprod(x,y):
    a,b,c,d = x
    h,i,j,k = y
    return (a*h-b*i-c*j-d*k, a*i+b*h+c*k-d*j,
            a*j+c*h+d*i-b*k, a*k+d*h+b*j-c*i)


def qinv(x):
    return (x[0],-x[1],-x[2],-x[3])


def face(t):
    return qprod(qprod(t[0], t[1]), qinv(qprod(t[3], t[2])))[0]


def tilt_checks():
    rnd=Random(150)
    def sphere():
        w=[rnd.randrange(-5,6) for _ in range(3)]
        r=sum(v*v for v in w)
        return (Q(121-r,121+r), *(Q(22*v,121+r) for v in w))
    t=0
    for _ in range(32):
        center=tuple(sphere() for _ in range(4))
        eps=Q(1,2**23)
        def perturb(x):
            a=rnd.randrange(1,4)
            u=Q(rnd.randrange(-10,11),20)*eps
            v=((1-u*u)/(1+u*u), *((i==a)*2*u/(1+u*u) for i in (1,2,3)))
            return qprod(x,v)
        left,right=[tuple(map(perturb,center)) for _ in (0,1)]
        orient=1 if face(center)>=0 else -1
        def lin(x):
            return orient*(sum(face(center[:i]+(x[i],)+center[i+1:]) for i in range(4))-3*face(center))
        total=lin(left)+lin(right)
        for mask in product((0,1),repeat=4):
            a,b=[tuple((left,right)[r^i][j] for j,i in enumerate(mask)) for r in (0,1)]
            assert lin(a)+lin(b)==total
            assert abs(lin(a)-orient*face(a))<=11*eps**2
            t+=1
    # Counts for the two partial-record incidents.
    nd=0
    for length in range(2,9):
        for bits in product((0,1), repeat=length):   # cost, pass=0, stop=1
            for m in (1,2,3,4):
                stop=next((j+1 for j in range(length) if sum(bits[:j+1])>=m),length)
                for j in range(length):
                    assert (j<stop)==(sum(bits[:j])<m)
                    if j>=stop: assert sum(bits[:stop])==m
                nd+=1
    return t,nd


def margin(table, coords):
    out=defaultdict(Q)
    for record,p in table.items():
        out[tuple(record[i] for i in coords)]+=p
    return out


def normalized(weights):
    den=sum(weights.values())
    return {k:Q(v,den) for k,v in weights.items()}


def kl(p,q):
    return sum(float(v)*log(v/q[x]) for x,v in p.items())


def conditional_info(p,A,B,C):
    joint=margin(p,A+B+C)
    ac=margin(p,A+C)
    bc=margin(p,B+C)
    c=margin(p,C)
    n=len(A)
    return sum(float(w)*log(w*c[x[n+len(B):]]/
                     (ac[x[:n]+x[n+len(B):]]*bc[x[n:]])) for x,w in joint.items())


def lift_checks():
    # Xfine=(B0,B1,B2), V=(V0,V1), previous L drawn only from V.
    # Decode B2 using (B1,V0), deliberately discarding B0, V1 and L.
    rng=Random(151)
    cnt=strict=leaks=0
    for _ in range(96):
        raw=normalized({x:rng.randint(1,19) for x in product((0,1), repeat=5)})
        co={k:Q(rng.randint(1,16),17) for k in product((0,1),repeat=2)}
        p={x+(l,):v*(co[x[3:]] if l else 1-co[x[3:]]) for x,v in raw.items() for l in (0,1)}
        given=(1,3)
        history=(0,1,3,4,5)
        h=margin(p,history)
        a=margin(p,(2,)+given)
        v=margin(p,given)
        q={x:h[tuple(x[i] for i in history)] * a[x[2],x[1],x[3]]/v[x[1],x[3]] for x in p}
        assert sum(q.values())==1
        lhs=kl(p,q)
        rhs=conditional_info(p,(2,),(0,4),given)
        assert isclose(lhs,rhs,abs_tol=1e-13)
        # A non-Markov coarser record can reveal the new bit outright.
        if -sum(float(w)*log(w/v[k[1:]]) for k,w in a.items())>rhs+.01:
            leaks+=1
        T=(3,5)
        assert margin(p,T)==margin(q,T)
        H=sum((sqrt(float(p[x]))-sqrt(float(q[x])))**2 for x in p)
        assert 0<H<=lhs+1e-14
        f={x:Q(rng.randint(-40,40),40) for x in p}
        def predictor(table):
            prob=margin(table,T)
            num=margin({k:w*f[k] for k,w in table.items()},T)
            return {k:v/prob[k] for k,v in num.items()}
        fp,fq=predictor(p),predictor(q)
        cost=sum(w*(fp[k]-fq[k])**2 for k,w in margin(p,T).items())
        assert float(cost)<=4*lhs
        strict+=int(cost>0)
        cnt+=1
    assert strict>80 and leaks==cnt
    return cnt,strict,leaks

def decoder_checks():
    # On a ring with shared walls, biased binary sites have product interior
    # kernels. The approximation has a different wall law given the same
    # bottom table, with a deterministic decoder driven by independent seeds.
    count=0
    atoms=tuple(product((0,1),repeat=4))
    subsets=tuple(c for j in range(5) for c in combinations(range(4),j))
    def coordinate(w,d,j):
        return w[j]^w[j-1]^d[j]
    for q in (Q(1,4),Q(1,3),Q(1,2)):
        # seed distribution for four wall errors and four interior coins
        pc={w:q**sum(w)*(1-q)**(4-sum(w)) for w in atoms}
        pp={w:Q(1,16) for w in atoms}
        for pattern in (1,6,11,15):
            def f(w,d):
                return (-1)**sum(coordinate(w,d,i) for i in range(4) if (pattern>>i)&1)
            for table in (pp,pc):
                joint={(w,d):table[w]*pc[d] for w in atoms for d in atoms}
                mean=sum(p*f(w,d) for (w,d),p in joint.items())
                vartot=1-mean**2
                charged=0
                for S in ((0,2),(1,3)):
                    coeff=defaultdict(Q)
                    weighted=defaultdict(Q)
                    for (w,d),p in joint.items():
                        key=tuple((w[i],d[i]) for i in range(4) if i not in S)
                        coeff[key]+=p
                        weighted[key]+=p*f(w,d)
                    charged += 1-sum(weighted[k]**2/p for k,p in coeff.items())
                assert vartot<=charged
                count+=1
            # On two shared-seed translates the physical change cannot
            # reach further than one step outside an arbitrary subset.
            for S in subsets:
                for w in atoms:
                    wd=tuple(x^(i in S) for i,x in enumerate(w))
                    for j in range(4):
                        if j not in S and (j-1)%4 not in S:
                            assert coordinate(w,w,j)==coordinate(wd,w,j)
    return count,len(subsets)*len(atoms)*12


def main():
    original=Path(__file__).with_name("README.md").read_text()
    assert list(map(int,re.findall(r"\\tag\{DC(\d+)\}",original)))==list(range(1,30))
    print("DC mesh | axial partitions / plaquettes",*wall_trees())
    print("DC signs | Haar tangent products / stopped words",*tilt_checks())
    print("DC conditional | exact KL / distinct / leaky exceptions",*lift_checks())
    print("DC seed groups | product variance / locality",*decoder_checks())
    print("DC1-29 finite checks PASS")


if __name__=="__main__":
    main()
