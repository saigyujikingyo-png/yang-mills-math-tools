"""One-step reconnection obstruction, with a rational weak-coupling example."""

from fractions import Fraction as F
from math import exp
import json
from pathlib import Path


def exp_partial(x, terms=32):
    term = total = F(1)
    for k in range(1, terms+1):
        term *= x/k
        total += term
    return total


def paths(L, length, color):
    assert L%4 == 0 and length in (1, 2)
    endpoints = set()
    for y in range(L):
        for z in range(L):
            start = 0 if length == 1 else (color-y-z)%2
            for x in range(start, L, 2*length):
                u, v = (x,y,z), ((x+length)%L,y,z)
                assert endpoints.isdisjoint((u,v))
                endpoints.update((u,v))
                if length == 2:
                    assert (sum(u)-color)%2 == (sum(v)-color)%2 == 0
    assert len(endpoints) == L**3//length
    return len(endpoints)//2


def exact_example():
    L, beta, b = 12, 256, F(9, 10)
    log_12, log_3, log_beta = F(5, 2), F(11, 10), F(111, 20)
    for x, target in [(log_12,12), (log_3,3), (log_beta,beta)]:
        assert exp_partial(x) > target
    mean_upper = (F(16,3)+4*log_12+12*log_3+6*log_beta)/(3*beta)
    for length, required in [(1,F(9,100)), (2,F(36,100))]:
        k = paths(L, length, 0)
        assert k == paths(L, length, 1)
        result = length**2*mean_upper/b + 1/exp_partial(2*k*(1-b)**2, 64)
        assert result < required
        print('beta=256, L=12, length, paths, strict upper', length, k,
              f'{float(result):.10f}')


if __name__ == '__main__':
    exact_example()
    for L in [8, 12, 24]:
        for length in [1, 2]:
            assert paths(L, length, 0) == paths(L, length, 1)
    here = Path(__file__).parent
    observed = json.loads((here/'mixed_paired_winding_seam_probe_data/results.json').read_text())
    signal = observed['2']['all']['short_one_seam']
    u = 1-signal['estimate']/(2*12**3)
    se = signal['se']/(2*12**3)
    b, k = 0.93, paths(12, 1, 0)
    print('ordinary coarse electric deficit and SE', u, se)
    print('substitution into raw upper bound and propagated SE',
          u/b+exp(-2*k*(1-b)**2), se/b)
