"""Construct and check exact support witnesses for four choices of time direction.

Only Python's standard library is used. A center C is encoded by moduli for
a product of cyclic groups, including the two copies for the Klein group.
The empty product is the trivial center. Integers here index group elements,
not elements of the Lie group.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, lcm, prod


class Table:
    """Operations on C + C-dual with alternated character pairing."""
    def __init__(self, moduli):
        self.mods = tuple(moduli)
        assert self.mods == (2, 2) or len(self.mods) <= 1
        assert all(m >= 2 for m in self.mods)
        self.c = c = prod(self.mods)
        self.e = lcm(*self.mods)
        self.E = tuple(range(c*c))
        group = tuple(product(*(range(m) for m in self.mods)))
        self.D = tuple(product(group, repeat=2))
        self.index = {x: i for i, x in enumerate(self.D)}
        self.zero = frozenset({0})
        self.whole = frozenset(self.E)
        self._lines = {}
        self.cyclic = sorted({self.span((x,)) for x in self.E}, key=order)
        self.cgens = {h: [] for h in self.cyclic}
        for x in self.E:
            self.cgens[self.line(x)].append(x)
        self.cidx = {h:i for i,h in enumerate(self.cyclic)}
        groups = {self.span((min(self.cgens[x]),min(self.cgens[y])))
                  for x in self.cyclic for y in self.cyclic if x<=y or not y<=x}
        assert self.zero in groups
        groups |= {self.perp(g) for g in groups}
        self.groups = tuple(sorted(groups, key=order))
        self.dual = {h:self.perp(h) for h in groups}
        assert all(self.dual[self.dual[h]] == h and
                   len(h)*len(self.dual[h])==c*c for h in groups)
        self.lags = tuple(h for h in self.groups if self.dual[h]==h)
        self.co = tuple(h for h in self.groups if self.dual[h]<=h)
        self.click = [tuple(i for i,l in enumerate(self.lags) if l<=h)
                      for h in self.co]

    @lru_cache(None)
    def add(self,x,y):
        return self.index[tuple(tuple((i+j)%m for i,j,m in zip(u,v,self.mods))
                          for u,v in zip(self.D[x],self.D[y]))]

    def mul(self,t,x):
        return self.index[tuple(tuple(t*i%m for i,m in zip(u,self.mods))
                               for u in self.D[x])]

    def line(self,x):
        if x not in self._lines:
            self._lines[x]=frozenset(self.mul(i,x) for i in range(self.e))
        return self._lines[x]

    def span(self,gens):
        h=self.zero
        for x in gens:
            if x not in h:
                h=frozenset(self.add(u,v) for u in self.line(x) for v in h)
        return h

    @lru_cache(None)
    def pair(self,x,y):
        (a,b),(u,v)=self.D[x],self.D[y]
        return sum((j*k-i*l)*(self.e//m)
                   for i,j,k,l,m in zip(a,b,u,v,self.mods)) % self.e

    def perp(self,h):
        return frozenset(x for x in self.E if all(self.pair(x,y)==0 for y in h))

    def cover(self,H,A):
        return H==frozenset().union(*(self.lags[i] for i in A if self.lags[i]<=H))

    def larger(self,A):
        """Exactly the extra generators in (3)."""
        return [h for h in self.co if len(h)>self.c and self.cover(h,A)]

    def obstruction(self,H,A):
        """Check all four supports of the nonnegative indicator tensor."""
        k=self.dual[H]
        assert k < H and self.cover(H,A)
        pair=next((x,y) for x in sorted(H) for y in sorted(H) if self.pair(x,y))
        assert not any(set(pair)<=self.lags[i] for i in A)
        for a in H:
            assert any(k|{a}<=self.lags[i] for i in A)
        return pair

    def cost(self,L0,A):
        return sum(len(L0 & self.lags[i])**3 for i in A)

    def minimum_covers(self,L0):
        """Exact minimum over all active sets for each offending H.

        Universe is H. Each L contained in H includes its radical. Search
        prunes by cost, with no LP or floating point.
        """
        for H,cand in zip(self.co,self.click):
            if len(H)<=self.c:
                continue
            inf=sum(len(L0 & self.lags[i])**3 for i in cand)+1
            best=inf
            sol=None
            touched={}
            cost={i:len(L0 & self.lags[i])**3 for i in cand}
            def rec(left,spend,A):
                nonlocal best,sol
                if spend>=best or spend>=touched.get(left,inf):
                    return
                touched[left]=spend
                if not left:
                    best,sol=spend,A
                    return
                x=min(left,key=lambda z:(sum(z in self.lags[i] for i in cand),z))
                for i in sorted(cand,key=lambda j:(cost[j],j)):
                    if x in self.lags[i]:
                        rec(left-self.lags[i],spend+cost[i],A+(i,))
            rec(H,0,())
            assert sol is not None and self.cost(L0,sol)==best
            self.obstruction(H,sol)
            yield best,sol,H

    def ordinary(self,order_A):
        assert len(self.mods)==1 and self.c%order_A==0
        a=order_A
        H=frozenset(i for i,((u,),(v,)) in enumerate(self.D)
                    if (u*a)%self.c==0 and v%a==0)
        assert H in self.lags
        return H

    def bits_perp(self):
        return tuple(sum(1<<x for x in h) for h in self.lags)


def order(h):
    return len(h),tuple(sorted(h))


def predict(n,a):
    assert n>1 and n%a==0
    r=gcd(a,n//a)
    return r**3*min((p*(p+1) if (n%(p*p)==0 and n%(p**3)!=0 and r%p==0)
                     else p**3+p) for p in range(2,n+1)
                    if n%p==0 and all(p%q for q in range(2,p)))


def test():
    trivial=Table(())
    assert len(trivial.co)==1 and not trivial.larger([0])
    count=0
    for n in [2,3,4,5,6,7,8,9,10,12,15,16,18,20,24,25,27]:
        h=Table((n,))
        checks=[]
        for a in range(1,n+1):
            if n%a: continue
            actual=min(h.minimum_covers(h.ordinary(a)),key=lambda t:t[0])
            assert actual[0]==predict(n,a),(n,a,actual[0],predict(n,a))
            checks.append((a,actual[0]))
            count+=1
        print("cyclic",n,"(kernel size, first obstruction)",checks)
        Table.add.cache_clear()
        Table.pair.cache_clear()
    k=Table((2,2))
    assert len(k.lags)==15 and len(k.groups)==67 and len(k.co)==31
    for L0 in k.lags:
        opts=list(k.minimum_covers(L0))
        assert sorted({x for x,_,H in opts if len(H)==8})==[10,80]
        assert [x for x,_,H in opts if len(H)==16]==[26]
    print("Smith cases",count,"Klein lagrangians",len(k.lags))


if __name__=='__main__':
    test()
