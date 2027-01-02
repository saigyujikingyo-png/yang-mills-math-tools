"""HT finite controls. No RG assumptions or production Wilson samples certified."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, prod, cos, pi


def tree_faces(L):
    # Axial forest on successively smaller subtori.
    d = len(L)
    fixed, schedule = set(), []
    def move(x,i):
        return x[:i]+((x[i]+1)%L[i],)+x[i+1:]
    def face(x,i,j):
        return {(x,i),(x,j),(move(x,i),j),(move(x,j),i)}
    for i in range(d):
        sites = list(product(*(range(n) for n in L[i+1:])))
        pre = (0,)*i
        for y in sites:
            for t in range(L[i]-1):
                fixed.add((pre+(t,)+y,i))
        # Root the seam tree at the origin of this transverse slice.
        for y in sorted(sites,key=sum,reverse=True):
            if not any(y):
                continue
            a = next(k for k,v in enumerate(y) if v)
            z = y[:a]+(y[a]-1,)+y[a+1:]
            x = pre+(L[i]-1,)
            schedule.append(((x+y,i), face(x+z,i,i+1+a)))
        for t in range(L[i]-2,-1,-1):
            for y in sites:
                x = pre+(t,)+y
                for j in range(i+1,d):
                    schedule.append(((move(x,i),j),face(x,i,j)))
    assert len(fixed)==prod(L)-1
    assert len(schedule)==(d-1)*(prod(L)-1)
    active = set()
    for pivot,edges in reversed(schedule):
        assert len(edges)==4 and pivot in edges-fixed and pivot not in active
        active.update(edges)
    return len(schedule)


def det_check(L,M):
    # Finite range positive convolution on a rectangular torus.
    z = .7
    def spectrum(sides):
        return [z*sum((1+cos(2*pi*y/n))/2 for y,n in zip(x,sides))/len(sides)
                for x in product(*(range(n) for n in sides))]
    a,b = spectrum(L),spectrum(M)
    r = min(L+M)
    for k in range(1,r):
        assert abs(sum(v**k for v in a)/len(a)-sum(v**k for v in b)/len(b))<1e-12
    u = sum(log(1-v) for v in a)/len(a)
    v = sum(log(1-v) for v in b)/len(b)
    assert abs(u-v) <= z**r/(1-z)


def check():
    geometries = [(4,), (3,5),(3,4,5),(3,3,4,5),(4,4,4,4),(5,4,6,7)]
    nf = sum(map(tree_faces,geometries))
    det_check((4,4,4,4),(8,8,8,8))
    det_check((3,4,5,6),(7,6,4,3))
    det_check((4,3,3,3),(8,3,3,3))
    for V in range(1,101):
        assert Q(3,2)*((3*16*V+1)-16*(3*V-3))==Q(147,2)
        assert Q(3,2)*((3*2*V+1)-2*(3*V-3))==Q(21,2)
    for y in (12,20,60):
        assert sum(3**(5*i)*exp(-y*(3**(.75*i)-1)) for i in range(100)) < 2
    checks=0
    # Positive transfer stress. CO1 direction model plus arbitrary common bulk.
    for colors in (2,3,11):
        for s in (4,5,9):
            r = lambda a: log(sum(colors**k for k in a))
            K = lambda a: r((a,)*4)
            C = 16*K(s)-K(2*s)
            assert K(s)<=C
            for j in range(2*s,10*s+1,2):
                x = j/(2*s)
                ub = (x**4-(x-1)**4)*K(s)
                A = r((j//2,)+(2*j,)*3)
                D = r((j,)+(2*j,)*3)
                assert K(j//2) <= ub+1.e-9
                assert 0 <= 2*A-D <= 128*K(j//2)
                # Unit-volume bulk shift vanishes even on unequal periods.
                assert 2*(j//2)*(2*j)**3==j*(2*j)**3
                checks += 1
    print(f'HT: {nf} Haar elimination pivots, 3 torus determinants, 200 bulk counts, 3 scalar tails, {checks} pressure checks.')


if __name__=='__main__':
    check()
