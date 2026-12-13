"""Sparse cubical chains over GF(2), independent of NumPy.

Exercises the actual layerwise construction of MONOPOLE, including a negative
test of what fails if one attempts to drop the small-component condition.
"""
from functools import lru_cache
from itertools import product
from random import Random

random = Random(913105)
period = 30000


def toggle(s, x):
    if x in s:
        s.remove(x)
    else:
        s.add(x)


def moved(point, j, d):
    v = list(point)
    v[j] = (v[j]+d) % period
    return tuple(v)


def displacement(x, y):
    return (y-x+period//2)%period-period//2


def boundary(z):
    out=set()
    for p, axes in z:
        for j in axes:
            rest=tuple(i for i in axes if i!=j)
            toggle(out,(p,rest))
            toggle(out,(moved(p,j,1),rest))
    return out


def path(x, y):
    ans=set()
    for i in range(len(x)):
        d=displacement(x[i],y[i])
        for _ in range(abs(d)):
            if d<0:
                x=moved(x,i,-1)
            ans.add((x,(i,)))
            if d>0:
                x=moved(x,i,1)
    assert x==y
    return ans


def matching(points):
    assert len(points)%2==0
    p=sorted(points)
    n=len(p)
    @lru_cache(None)
    def best(mask):
        if not mask:
            return 0, ()
        i=(mask&(-mask)).bit_length()-1
        opts=[]
        for j in range(i+1,n):
            if (mask>>j)&1:
                rem,corr=best(mask^(1<<i)^(1<<j))
                dist=sum(abs(displacement(a,b)) for a,b in zip(p[i],p[j]))
                opts.append((dist+rem,((i,j),)+corr))
        return min(opts)
    cost,wires=best((1<<n)-1)
    out=set()
    for i,j in wires:
        out^=path(p[i],p[j])
    assert len(out)==cost
    assert boundary(out)=={(x,()) for x in p}
    return out


def fill(edges):
    assert not boundary(edges)
    if not edges:
        return set()
    base=next(iter(edges))[0]
    current=edges.copy()
    surf=set()
    for i in range(len(base)):
        new=set()
        for p,(a,) in current:
            if i==a:
                continue
            d=displacement(p[i],base[i])
            for _ in range(abs(d)):
                if d<0:
                    p=moved(p,i,-1)
                toggle(surf,(p,tuple(sorted((i,a)))))
                if d>0:
                    p=moved(p,i,1)
            toggle(new,(p,(a,)))
        current=new
    assert not current and boundary(surf)==edges
    return surf


def period_pair(s):
    # Pair with six basic complement planes fixed at coordinate 0.
    out=set()
    for p,axes in s:
        if all(p[i]==0 for i in axes):
            toggle(out,axes)
    return out


def repair(j):
    assert not boundary(j)
    crossing={}
    horizontal={}
    for (t,*loc),(a,) in j:
        if a==0:
            crossing.setdefault(t,set()).add(tuple(loc))
        else:
            horizontal.setdefault(t,set()).add((tuple(loc),(a-1,)))
    matching_at={t:matching(pts) for t,pts in crossing.items()}
    out=set()
    for t,z in matching_at.items():
        for xyz,(a,) in z:
            toggle(out,((t,*xyz),(0,a+1)))
    for t in (set(crossing)|set(horizontal)|{(i+1)%period for i in crossing}):
        d=horizontal.get(t,set()) ^ matching_at.get(t,set())
        d^=matching_at.get((t-1)%period,set())
        for xyz,(a,b) in fill(d):
            toggle(out,((t,*xyz),(a+1,b+1)))
    assert boundary(out)==j
    return out


def local_loops():
    different=0
    max_len=0
    for _ in range(350):
        seed=[]
        for _ in range(random.randint(2,15)):
            axes=tuple(sorted(random.sample(range(4),2)))
            p=tuple(random.randrange(-3,3)%period for _ in range(4))
            seed.append((p,axes))
        b=set(seed)
        j=boundary(b)
        assert len(j)<period//100
        c=repair(j)
        if b!=c:
            different+=1
        assert not period_pair(b^c)
        max_len=max(max_len,len(j))
    print("MONOPOLE 350 random local loops,",different,"different fillings,",
          "max current length",max_len,"all periods checked")


def large_failure():
    global period
    old=period
    period=12
    try:
        halves=[{((t,x,0,0),(0,1)) for t,x in product(range(period),range(a,b))}
                for a,b in ((0,period//2),(period//2,period))]
        j=boundary(halves[0])
        assert j==boundary(halves[1])
        assert period_pair(halves[0]^halves[1])=={(0,1)}
        candidate=repair(j)
        fails=sum(bool(period_pair(candidate^b)) for b in halves)
        assert fails==1
        print("MONOPOLE negative test: two antipodal world lines,",
              "same boundary, one unavoidable flux mismatch")
    finally:
        period=old


if __name__=="__main__":
    local_loops()
    large_failure()
