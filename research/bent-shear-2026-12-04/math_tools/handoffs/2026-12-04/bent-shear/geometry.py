"""Exact incidence checks for the folded loops and the independent conditional links."""
from collections import Counter
from fractions import Fraction as F


def geometry(L):
    def move(u,axis,direction=1):
        v=list(u);v[axis]=(v[axis]+direction)%L
        return tuple(v)
    def detour(u,d,k,s):
        p=u if s==1 else move(u,k,-1)
        far=move(u,k,s)
        return {(p,k),(far,d),(move(p,d),k)},(far,d)
    def plaquette(u,i,j):
        return {(u,i),(move(u,i),j),(move(u,j),i),(u,j)}
    sites=[(x,y,z) for x in range(L) for y in range(L) for z in range(L)]
    faces=[plaquette(u,i,j) for u in sites for i in range(3) for j in range(i)]
    nearby={}
    for face in faces:
        for e in face:nearby.setdefault(e,set()).update(face-{e})
    chosen={((x,y,z),0) for x in range(L) for y in range(L) for z in (1,2)
            if (y%2==0)==(z==2)}
    assert len(chosen)==L*L and not any(nearby[e]&chosen for e in chosen)
    coefficients=Counter();pairs=Counter()
    integrals=0
    for u in sites:
        if u[2]!=1:continue
        for d in (0,1):
            for sign in (-1,1):
                a,cap_a=detour(u,d,2,1);b,cap_b=detour(u,d,1-d,sign)
                assert not a&b and len(a|b)==6
                assert not any(cap_b in nearby[e] for e in a)
                assert not any(cap_a in nearby[e] for e in b)
                coupled={(x,y) for x in a for y in b if y in nearby[x]}
                assert len(coupled)==2
                integrals+=2
                support=frozenset(a|b)
                coefficients[support]+=1 if d==0 else -1
                if len(support&chosen)==2:
                    q=frozenset(support&chosen)
                    if all(e[1]==0 for e in q) and len({e[0][2] for e in q})==2:
                        assert q=={cap_a,cap_b} and len({e[0][1] for e in q})==2
                        pairs[q]+=1
    assert len(coefficients)==4*L*L and all(abs(x)==1 for x in coefficients.values())
    assert len(pairs)==L*L and set(pairs.values())=={1}
    assert sum(F(v,2*L)**2/4 for v in coefficients.values())==F(1,4)
    return dict(independent_links=len(chosen),orthogonal_pairs=len(pairs),
                distinct_chairs=len(coefficients),valid_four_edge_integrals=integrals)


def lower(beta):
    s=1/(4+6*beta);c=3*s/(3+12*beta)
    return (s*s+s*c)/2


def results():
    return dict(boxes={str(L):geometry(L) for L in (4,6,8)},
                floors={str(b):str(lower(b)) for b in (F(2299188,10**6),F(2510363,10**6))})


if __name__=="__main__":print(results())
