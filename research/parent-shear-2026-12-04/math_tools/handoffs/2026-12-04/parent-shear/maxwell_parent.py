"""Four-axis integer convolution for the unshifted Maxwell denominator of the local two-time wave."""
from fractions import Fraction as F
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from math import comb
from pathlib import Path

import measure

HERE = Path(__file__).resolve().parent


def certificate(steps=256):
    assert steps > 0 and steps % 2 == 0
    divisor = 8 ** steps
    bins = [[comb(n, k) for k in range(n + 1)] for n in range(steps + 1)]

    @cache
    def counts(target):
        if not target:
            return [1] + [0] * steps
        a, *other = target
        prev = counts(tuple(other))
        axis = {k: bins[k][(k+a)//2] for k in range(a, steps+1, 2)}
        return [sum(bins[n][k] * axis[k] * prev[n-k] for k in range(a,n+1,2))
                if (n - sum(target)) % 2 == 0 else 0 for n in range(steps+1)]

    @cache
    def green_at(abs_sorted):
        total = 0
        for count in counts(abs_sorted)[:-1]:
            total = 8 * total + count
        return total

    def green(r):
        return green_at(tuple(sorted(map(abs,r))))

    def delta(r, i, j):
        plus, minus, both = list(r), list(r), list(r)
        plus[i] += 1
        minus[j] -= 1
        both[i] += 1
        both[j] -= 1
        return green(both) - green(plus) - green(minus) + green(r)

    tail = counts((0,0,0,0))[-1]

    @cache
    def phi(x,z,t):
        r = (x,0,z,t)
        def squared(n):
            return max(abs(n)-tail,0)**2, (abs(n)+tail)**2
        kk = [squared(delta(r,i,i)+delta(r,2,2)) for i in (0,1)]
        xy = [squared(delta(r,i,1-i)) for i in (0,1)]
        return tuple(F(3*(sum(pair[k] for pair in kk)-sum(pair[1-k] for pair in xy)),
                       2*divisor**2) for k in (0,1))

    def response(x,t):
        return measure.sub(phi(x,0,t),phi(x,1,t))

    c = [[response(x,t) for t in (1,2)] for x in (0,1)]
    w = [[phi(abs(i-j),0,0) for j in (0,1)] for i in (0,1)]
    d = [[phi(0,0,i+j) for j in (1,2)] for i in (1,2)]
    odd = [[tuple(2*v for v in response(0,i+j)) for j in (1,2)] for i in (1,2)]
    spec = spec_from_file_location("round36_maxwell",HERE.parent/"innovation36-proof/maxwell.py")
    upstream = module_from_spec(spec)
    spec.loader.exec_module(upstream)
    assert upstream.response_intervals(steps) == (c,w,odd,F(tail,divisor))
    det = upstream.det_interval(c)
    assert det[0] > 0
    cap = upstream.relative_lower(c,w,d)
    row = measure.lower(c,w,d)
    assert row["eta"] == float(cap)
    return {"steps":steps,"single_kernel_error":float(F(tail,divisor)),
            "mother_gram":[[list(map(float,v)) for v in line] for line in d],
            "mother_bound":row,"odd_bound":float(upstream.relative_lower(c,w,odd)),
            "rounded_down_millionths":int(cap*10**6)}


if __name__ == "__main__":
    import json
    print(json.dumps(certificate(),indent=2))
