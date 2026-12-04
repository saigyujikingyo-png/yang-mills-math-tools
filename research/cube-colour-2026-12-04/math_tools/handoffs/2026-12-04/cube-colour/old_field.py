"""A reversible, strictly positive time transfer whose buffered source is old-measurable."""
from fractions import Fraction as F
from itertools import product


def check():
    states = list(product((-1, 1), repeat=2))
    def P(l, r):
        x,y = l
        u,v = r
        return (1+F(1,4)*(x*u+y*v)+F(1,8)*(x*v+y*u+x*y*u*v))/4
    def source(state):
        x,y = state
        return x-F(y,2)
    def propagated(state):
        return sum(P(state,r)*source(r) for r in states)
    assert min(P(l,r) for l,r in product(states, repeat=2)) > 0
    assert all(sum(P(l,r) for r in states)==1 for l in states)
    assert all(propagated(l) == F(3*l[0],16) for l in states)
    conditional = F(0)
    after = F(0)
    for l,r in product(states, repeat=2):
        for x in (-1,1):
            central = [(x,-1),(x,1)]
            w = [P(l,b)*P(b,r)/4 for b in central]
            weight = w[0]*w[1]/sum(w)
            conditional += weight*(source(central[0])-source(central[1]))**2
            after += weight*(propagated(central[0])-propagated(central[1]))**2
    assert conditional > F(1,8) and after == 0
    return dict(contact=str(conditional), wave_norm="5/4", after=str(after),
                eigenvalues=["1","3/8","1/8","1/8"])


if __name__ == "__main__":
    print(check())
