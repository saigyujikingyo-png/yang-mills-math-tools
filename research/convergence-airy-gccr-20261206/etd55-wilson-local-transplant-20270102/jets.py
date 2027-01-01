"""Exact checks of JT. Toy labels and SU(2) identities, no equilibrium ensemble."""
from fractions import Fraction as Q
from itertools import product, permutations
from collections import defaultdict
from random import Random

# T_i^a=(a+1) s_{i+a} (G_i+G_{i+1}), iid uniform signs s, iid normal G.
# Include both self-overlaps and ordered pairs. Averaging signs separately
# would kill the entire contribution.
def jets(h):
    r = defaultdict(Q)
    n = 0
    for i,j,a,b in product(range(h), range(h), range(2), range(2)):
        xs, ys = {i,(i+1)%h}, {j,(j+1)%h}
        gauss = len(xs & ys)
        signs = int((i+a)%h == (j+b)%h)
        cov = -Q((a+1)*(b+1)*gauss*signs,2)
        if not cov:
            continue
        # Each T multiplies one external scalar at a signed offset.
        for first,last in ((i-2*a,j-2*b),(j-2*b,i-2*a)):
            k = (first-last+h//2)%h-h//2
            r[k] += cov/(2*h)
            n += 1
    return dict(r),n
for size in [7,8,11,16,27]:
    a, n = jets(size)
    assert a == {0:Q(-5),3:Q(-1),-3:Q(-1)} and n==8*size
assert jets(6)[0]!=a

# Polarize before rooting.
def tensor(h):
    t=defaultdict(Q)
    for root in range(h):
        for u in permutations([-2,0,1,1]):
            y=tuple((x+root)%h for x in u)
            t[tuple((x-y[-1]+h//2)%h-h//2 for x in y[:-1])]+=Q(1,24*h)
    return dict(t)
assert tensor(8)==tensor(13)==tensor(21) and sum(tensor(8).values())==1

# Cover division. z^h-1 vanishes on the mesh while its quotient does not.
def div(f):
    t=defaultdict(int)
    for k,v in f.items():
        for i in range(min(k,0),max(0,k)):
            t[i]+=v*(1 if k>0 else -1)
    return t
def cyc(f,h):
    a=[0]*h
    for k,v in f.items():
        a[k%h]+=v
    return tuple(a)
for h in [8,9,13,21]:
    t=cyc(div(a),h)
    assert tuple(t[(i-1)%h]-t[i] for i in range(h))==tuple(
        v-(sum(a.values()) if i==0 else 0) for i,v in enumerate(cyc(a,h)))
    f={h:1,0:-1}
    assert not any(cyc(f,h)) and all(cyc(div(f),h))

# Last argument shift. Old indicator belongs to y+1 after rebasing.
count=fail=0
h=8
F=[2,3,-1,4,1,6,2,-3]
G=[0,1,2,4,-5,0,1,2]
for flags in product((0,1),repeat=h):
    J=[(1-flags[i])*(1-flags[(i+1)%h]) for i in range(h)]
    original=correct=wrong=0
    for x in range(h):
        original+=J[x]*(F[x-1]-F[x])*G[x]
        j,k=J[x],J[(x+1)%h]
        both=j*k
        old,new=F[x]*G[x],F[x]*G[(x+1)%h]
        correct+=both*(new-old)+(k-both)*new-(j-both)*old
        wrong+=j*(new-old)
    assert original==correct
    count+=1
    fail+=(original!=wrong)
assert fail>0

# Exact SU(2) multiplication in unit quaternions.
def mul(a,b):
    r,x,y,z=a
    s,u,v,w=b
    return (r*s-x*u-y*v-z*w,r*u+x*s+y*w-z*v,r*v+y*s+z*u-x*w,r*w+z*s+x*v-y*u)
def inv(a): return (a[0],-a[1],-a[2],-a[3])
def adj(a,b): return mul(mul(a,b),inv(a))
def tri(a,b,c): return mul(mul(a,b),c)
def shift(p,i):
    q=list(p)
    q[i]+=1
    return tuple(q)
def plaquette(U,p,i,j):
    return mul(mul(U[p,i],U[shift(p,i),j]),
               inv(mul(U[p,j],U[shift(p,j),i])))
def unit(v):
    n=sum(x*x for x in v)
    return (Q(1-n,1+n),)+tuple(Q(2*x,1+n) for x in v)
rng=Random(5513)
bad=0
for _ in range(100):
    U={(p,i):unit([rng.randint(-3,3) for _ in range(3)])
       for p in product((0,1),repeat=3) for i in range(3) if p[i]==0}
    p=(0,0,0)
    def A(i,j): return plaquette(U,p,i,j)
    def B(k,i,j): return adj(U[p,k],plaquette(U,shift(p,k),i,j))
    left=tri(A(0,1),B(1,0,2),A(1,2))
    right=tri(B(0,1,2),A(0,2),B(2,0,1))
    assert left==right
    bad+=left!=tri(A(0,2),B(0,1,2),B(2,0,1))
assert bad>0
print("JT: 5 cycles with ordered pairs/self-pairs, 3 tensors, 4 Laurent alias controls.")
print("Indicator rebases", count, "wrong if unshifted", fail)
print("SU(2) exact Bianchi",100,"wrong if two factors exchanged",bad)
