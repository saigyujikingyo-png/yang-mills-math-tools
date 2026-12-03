"""Two bounded local probes with the same matrix moments and different source gaps."""
from fractions import Fraction as F
from itertools import product
from math import prod

nodes = [F(i, 8) for i in range(1, 6)]
active = F(3, 4)
# Each cardinal polynomial is bounded on the unit interval by the product
# of the reciprocals of its four node spacings.
bounds = [1/prod(abs(t-u) for u in nodes if u != t) for t in nodes]
epsilon = 1/(10*max(bounds))


def cardinal(t, x):
    return prod((x-u)/(t-u) for u in nodes if u != t)


def moments(weights, tail):
    return [active**j+sum(w*t**j for w,t in zip(weights,nodes))
            + sum(w*x**j for w,x in tail) for j in range(5)]


def check():
    original = moments([F(1,5)]*5, [])
    nu = [original[j]-original[j+2] for j in range(3)]
    u = 1-active**2
    response = u*(active-nu[1]/nu[0])
    cost = u-u*u/nu[0]
    residual = nu[2]-nu[1]**2/nu[0]
    assert response > 0 and 0 < response**2/cost < residual
    for n in (1, 2, 5, 12, 32):
        tail = [(epsilon*F(1,2)**(i*i+i),F(i+6,i+7)) for i in range(1,n+1)]
        weights = [F(1,5)-sum(w*cardinal(t,x) for w,x in tail) for t in nodes]
        assert min(weights) >= F(1,10)
        assert moments(weights,tail) == original
        for (w,x), j in product(tail,range(5)):
            assert sum(cardinal(t,x)*t**j for t in nodes) == x**j
        assert all(w > 0 for w,x in tail)
    print('5 matched time moments;', 'response', response, 'gain fraction', response**2/(cost*residual))


if __name__ == '__main__':
    check()
