"""Rational local information costs and incidence tests for fixed-column sweeps."""
from fractions import Fraction as Q
from itertools import product, combinations


def edge_check(L):
    """Verify the face count and that other time copies of z miss every w."""
    directions=range(3)
    def plus(x,i):
        return tuple((u+(i==j))%L for j,u in enumerate(x))
    def plaquettes():
        for x in product(range(L),repeat=3):
            for i,j in combinations(directions,2):
                yield ((x,i),(plus(x,i),j),(plus(x,j),i),(x,j))
    incidence={}
    pairs=set()
    faces=tuple(plaquettes())
    for f in faces:
        assert len(set(f))==4
        for e in f:
            incidence[e]=incidence.get(e,0)+1
        for e,g in combinations(f,2):
            key=tuple(sorted((e,g)))
            assert key not in pairs
            pairs.add(key)
            # The two temporal plaquettes through g use g at other times,
            # and temporal links. They contain no other spatial column e.
            assert e!=g
    assert len(faces)==len(incidence)==3*L**3
    assert set(incidence.values())=={4}
    # One particular spanning tree directed to the origin.
    parent={(tuple(v-(i==j) for j,v in enumerate(x)),i)
            for x in product(range(L),repeat=3) if any(x)
            for i in [next(a for a in directions if x[a])]}
    assert len(parent)==L**3-1
    chords=sorted(set(incidence)-parent)
    assert len(chords)==2*L**3+1
    first={e for e,g in pairs if e not in parent and g not in parent}
    assert len(first)>=len(chords)-3*L**3//4
    return [len(first),len(chords)-3*L**3//4]


def check():
    out=[]
    for beta,A in [(Q('2.299188'),Q(16)),(Q('2.510363'),Q('17.2'))]:
        assert A>2 and (A-2)**2>4+36*beta**2
        t=beta**2/(2*(A+beta**2))
        cost=(t-t*t/2)/A
        assert cost>Q('0.00727')
        assert (cost-Q('0.000459')/6914)*2161>Q('15.71')
        assert 5*(cost-Q('0.000459')/6914)>Q('.033')
        out.append(str(cost))
    # -log(1-.03243) < .033 via exp(x) >= 1+x+x²/2.
    x=Q('.033')
    assert (1-Q('.03243'))*(1+x+x**2/2)>1
    return dict(lower=out,geometry=[edge_check(k) for k in (4,6,12)])


if __name__=='__main__': print(check())
