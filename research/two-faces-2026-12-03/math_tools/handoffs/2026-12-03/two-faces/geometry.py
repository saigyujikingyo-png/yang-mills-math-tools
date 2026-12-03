"""Enumerate cubic plaquette supports. Exact arithmetic for the full-lattice leading terms."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
from math import factorial
import json

def add(p,i,s=1):return tuple(x+(s if j==i else 0) for j,x in enumerate(p))
def edge(p,q):return tuple(sorted((p,q)))
def face(x,i,j):
    a,b=add(x,i),add(x,j)
    c=add(a,j)
    return frozenset((edge(x,a),edge(x,b),edge(a,c),edge(b,c)))
def neighbours(x):
    for a in range(3):
        for s in (-1,1): yield add(x,a,s)
def cycle_set(n):
    base=(0,0,0)
    out=set()
    def visit(path):
        p=path[-1]
        if len(path)==n:
            if base in neighbours(p):out.add(frozenset(edge(a,b) for a,b in zip(path,path[1:]+[base])))
            return
        for w in neighbours(p):
            if w not in path:visit(path+[w])
    visit([base])
    return out
def run():
    assert __debug__
    four=cycle_set(4)
    six=cycle_set(6)
    cells={face(pos,a,b) for pos in product(range(-3,4),repeat=3)
             for a,b in combinations(range(3),2)}
    assert four<=cells
    assert all(len(a&b)<=1 for a,b in combinations(cells,2))
    tests=Counter()
    for a in four:
        hits=[b for b in cells if len(a&b)==1]
        assert len(hits)==12
        for b in hits:
            r=a^b
            overlap=Counter(len(c&r) for c in cells if c&r)
            assert len(r)==6
            assert [p for p in cells if (p^r) in cells] in ([a,b],[b,a])
            opposite=any(len({v[i] for e in a|b for v in e})==1 for i in range(3))
            if opposite:
                assert overlap=={1:18,3:2}
                assert not any(len(c^r)==6 for c in cells)
                tests['flat']+=1
            else:
                assert overlap[2]>0
                tests['bent']+=1
    assert (len(four),len(six))==(12,132)
    ke=lambda l:Q(2**l,factorial(l+1))
    ru=Q(1,2)
    norm=1-ru**2
    # U=Xp Xq-R/2. Genuine shared second representation and ground quotient.
    rem=ke(2)-1
    first=Q(1,2)
    last=-rem*norm
    assert (norm,rem,last,first*last)==(Q(3,4),Q(-1,3),Q(1,4),Q(1,8))
    k1,k2=Q(1,2),norm/2
    trial_norm=Q(1,2)
    worst=last**2/(k2*trial_norm)
    assert worst==Q(1,3)
    assert 7+15<9+14 and 7+15==22
    for l,d in product((10,12),range(4,21,2)):
        assert d+max(0,l-d//4)>=13
    # Terms left free within the proved orders affect neither leading coefficient.
    checks=0
    for a,b,c,d,e in product(range(-2,3),repeat=5):
        mm=({7:first,8:Q(a)},{14:Q(b),15:Q(c)},{9:Q(d)},{15:last,16:Q(e)})
        de=Counter()
        for i,j,s in [(0,3,1),(1,2,-1)]:
            for r,m in mm[i].items():
                for t,n in mm[j].items():de[r+t]+=s*m*n
        assert de[22]==Q(1,8) and min(de)==22
        checks+=1
    # If a 14th order off-diagonal met an 8th order leak, it could cancel.
    assert first*last-Q(1,2)*Q(1,4)==0
    return dict(four_cycles=len(four),six_cycles=len(six),pairs=dict(tests),
                fundamental=str(ke(1)),adjoint=str(ke(2)),shared_net=str(rem),
                gram_at_zero=[str(k1),str(k2)],det_at_22=str(first*last),
                fraction_at_10=str(worst),free_cross_checks=checks,
                independent_edge_mistake=str((ke(1)**2-1)*norm))
if __name__=='__main__':print(json.dumps(run(),indent=2,sort_keys=True))
