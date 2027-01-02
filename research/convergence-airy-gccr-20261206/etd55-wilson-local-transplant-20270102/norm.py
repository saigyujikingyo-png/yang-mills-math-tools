"""Exact finite control of the independent reset mark and connected flag mergers."""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

def add(x,y):
    return tuple((x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0)
                 for i in range(max(len(x),len(y))))
def mul(x,y):
    a=[0]*(len(x)+len(y)-1)
    for i,u in enumerate(x):
        for j,v in enumerate(y):
            a[i+j]+=u*v
    return tuple(a)

one=(F(1),)
def term(i,k):
    p=(F(1,factorial(k)),)
    for _ in range(k):
        p=mul(p,(F((-1)**i,67),F(i-2,103)))
    return p
def quad(p):
    return sum(abs(x)*2**i for i,x in enumerate(p))
def derivative(p,z):
    return sum(i*x*z**(i-1) for i,x in enumerate(p) if i)

# Four singleton seeds and edge corrections with both signs. A correction
# is present only where its support meets at least one flag.
edges=[(1<<i)|(1<<((i+1)%4)) for i in range(4)]
Q=100
w=F(1,5000)
components={}
seen=0
weighted=[F(0)]*4
for flags in range(1,16):
    choices=[range(3) if flags&e else range(1) for e in edges]
    for counts in product(*choices):
        links=[i for i,c in enumerate(counts) if c]
        support=flags
        for i in links:
            support|=edges[i]
        hit=flags&-flags
        for _ in range(4):
            for i in links:
                if edges[i]&hit:
                    hit|=edges[i]
        if hit!=support:
            continue
        value=(w**flags.bit_count(),)
        for i,c in enumerate(counts):
            value=mul(value,term(i,c))
        for z in [F(-1),F(-1,5),F(0),F(3,5),F(1)]:
            assert abs(derivative(value,z))<=quad(value)
        for j in range(4):
            if support&(1<<j):
                weighted[j]+=Q**flags.bit_count()*quad(value)
        assert Q**flags.bit_count()>=Q
        components[flags,support]=add(components.get((flags,support),()),value)
        seen+=1
assert max(weighted)<1

def rebuild(remaining,used=0):
    if remaining==0:
        return one
    first=remaining&-remaining
    out=()
    for (flags,support),poly in components.items():
        if flags&first and not used&support and remaining&support==flags:
            out=add(out,mul(poly,rebuild(remaining^flags,used|support)))
    return out

for flags in range(16):
    val=(w**flags.bit_count(),)
    for i,e in enumerate(edges):
        if e&flags:
            val=mul(val,add(add(one,term(i,1)),term(i,2)))
    assert val==rebuild(flags)

# Absolute charge per unit marked term. Removing the compulsory flag
# destroys the rescaling margin, even for a single attachment.
assert abs(derivative(term(0,1),F(0)))>1/F(Q)
assert F(1,10)*16+F(16,128)==F(69,40)<2
# Units of all native tori under every finite prefix reset,
# including intervals with neighboring-index transitions.
stages=[4+i//3 for i in range(60)]
blocks=[1]+[2*j+1 for j in stages[1:]]
sizes=[prod(blocks[:i+1]) for i in range(len(blocks))]
checks=0
for k in range(len(stages)-1):
    h=4*(k+5)
    m=k+int(stages[k]!=stages[k+1])
    if m+1<len(stages):
        assert stages[m+1]==stages[m]
    for t in range(m,len(stages)):
        assert h*sizes[t]//sizes[k]==h*prod(blocks[k+1:t+1])
        assert (h*sizes[t]//sizes[k])%4==0
        checks+=1
print("flag masks",16,"connected lists",seen,"derivative checks",5*seen,
      "prefix unit checks",checks,"loss exponent 69/40")
