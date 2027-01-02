"""Cover retraction, lift, and root multiplicity checks in finite dimensions."""
from itertools import product, combinations

def distance(x,y,n):
    return min((x-y)%n,(y-x)%n)
def fold(i,l,n):
    if i <= l:
        return i
    return max(0,2*l-i)
def diam(shape,n):
    return max(distance(x,y,n) for x,y in combinations(shape,2))
def lifts(shape,n):
    return tuple((y-shape[0]+n//2)%n-n//2 for y in shape)
def valid_hit_count(shape,n):
    orbit={frozenset((x+t)%n for x in shape) for t in range(n)}
    assert len(orbit)==n
    assert sum(0 in s for s in orbit)==len(shape)
folds=0
for h in range(4,33):
    for l in range(h//2+1):
        f=[fold(x,l,h) for x in range(h)]
        assert f[:l+1]==list(range(l+1)) and max(f)==l and min(f)==0
        for i,j in combinations(range(h),2):
            assert abs(f[i]-f[j])<=distance(i,j,h)
            folds+=1
lifts_tested=0
for h,H in [(192,257),(257,192),(256,292),(524,521)]:
    for start in (0,1,h//2,h-2,h-1):
        for S in combinations(range(min(h,H)//64+1),3):
            X=[(start+x)%h for x in S]
            v=lifts(X,h)
            assert diam(X,h)==max(v)-min(v)
            Y=[(H-1+x)%H for x in v]
            assert lifts(Y,H)==v
            valid_hit_count(X,h)
            valid_hit_count(Y,H)
            lifts_tested+=1
# Two-dimensional connected covers, given explicitly as chains of radius-r
# balls. Project the centers into nonisomorphic periods and check inclusion.
checks=0
for n,k,l in [(9,11,4),(11,8,3),(8,7,3)]:
    torus=list(product(range(n),repeat=2))
    def dist(x,y,n):
        return max(distance(a,b,n) for a,b in zip(x,y))
    def f(x):
        return tuple(fold(i,l,n) for i in x)
    for x,y in product(torus,repeat=2):
        assert dist(f(x),f(y),k)<=dist(x,y,n)
        checks+=1
        if dist(x,y,n)==1:
            assert sum(distance(a,b,k) for a,b in zip(f(x),f(y)))<=2
            if sum(distance(a,b,n) for a,b in zip(x,y))==1:
                assert sum(distance(a,b,k) for a,b in zip(f(x),f(y)))<=1
# Oriented projection of two nested windows cannot acquire a deleted parent.
for L in [3,5,9,31,101]:
    for p in range(128,16000,4):
        assert L*(p//512)+L-1<=L*p//64
print("fold distances",folds,"lift and hit tests",lifts_tested,
      "product contractions",checks,"projection guard passed")
