"""Exact finite component-budget and parallel odds tests for ETD31."""
from fractions import Fraction as F
from math import prod
from random import Random
rng=Random(31031)
count=0; odds_count=0
for _ in range(1500):
    A=rng.randrange(4,51)
    q=F(rng.randrange(1,100),100)
    cuts=sorted(rng.sample(range(1,A),rng.randrange(0,A)))
    sizes=[b-a for a,b in zip([0]+cuts,cuts+[A])]
    def u(n):return min(F(1),32*q**n)
    S=max(n*u(n) for n in range(1,A+1))
    assert sum(n*u(n) for n in sizes)<=A*u(A)+2*(len(sizes)-1)*S
    count+=1
    v=[F(rng.randrange(-999,1000),1000) for j in range(rng.randrange(1,20))]
    p=prod(1+x for x in v);m=prod(1-x for x in v)
    assert abs((p-m)/(p+m))<=min(F(1),sum(abs(x) for x in v))
    odds_count+=1
print('PASS',count,'component budgets;',odds_count,'parallel odds tests')
