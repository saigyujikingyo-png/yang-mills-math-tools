"""Finite checks for Wide.md, using exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product

half = F(1, 2)


def powers(nu):
    w = (nu - F(1, 18)) / 8
    zeta = w / 20
    a = F(1, 4) - 3*nu/2 + w
    s = half - 4*nu + 3*w
    r = s + w
    span = r + w
    e = -half + zeta
    k = e + r - nu
    d = -half + r - nu + 6*zeta
    eps = -half
    q = a - nu
    t = -2*a + 3*q/2
    mu = max(-2*nu, eps+2*a, eps+3*nu/2, eps+q+nu)
    assert q > 0 and a < s and s <= r <= span
    assert 2*t-a-eps == -2*w
    assert -s-4*nu-eps == -3*w
    assert q+a-s == -w
    assert r+d == -64*w+6*zeta
    assert span+s+e-nu == -64*w+zeta
    assert -1+a+3*r == -95*w
    assert eps+2*a-t == -31*w/2
    assert a+t == -35*w/2
    assert a-3*nu == -35*w
    assert eps+3*a == -33*w
    assert r>3*nu/2
    if w == 0:
        assert r == s == F(5,18)
        assert a == F(1,6)
        assert e+2*r>0
    data = {
        'S3,S4': [r+k, k-d, r+d, 3*r-1, a-s, nu-r, r-1],
        'S11': [3*r-1, a+3*r-1, 2*d+5*r-1, 3*r/2-half],
        'S12': [4*r-1-s, 4*r-2*s-2],
        'S14': [s+d, span+s+e-nu, s-r, s-span, a-1, s-1, span-1],
        'E7': [eps+a-t, eps+2*a-t, eps-t],
        'E9,E14': [a-3*nu, -2*nu],
        'E19': [mu, nu-F(1, 7)],
        'E20': [t, eps+2*a, 2*eps+4*a, eps+2*a-3*nu, q+a-s],
        'E21': [a+t, eps+3*a, 2*eps+5*a, eps+a, eps+3*a-3*nu,
                q+mu, q+a-s, eps+q+a, eps+q+2*a],
        'E22': [-3*nu],
        'E23': [eps+3*a, a-3*nu, a-s, eps+a, -s-4*nu-eps],
        'E24': [t+a, t+eps+3*a, t-a, t+a-3*nu, q-a, 3*q-s-4*a-eps],
        'E25': [a-5*nu, a+eps],
        'T15': [2*t-a-eps, -s-4*nu-eps, q+a-s],
    }
    for tag, values in data.items():
        target = w if tag.startswith('E') or tag == 'T15' else zeta
        assert max(values) <= -target, (tag, nu, w, values)
    return sum(map(len, data.values()))


def tail_swaps():
    # Each word is an ordered tuple of signed straight segments.
    # Axis 3 is the last, the only one forbidden as a width.
    tests=0
    for direct in product((-161,-64,-1,0,65,128),repeat=4):
        for short in product((-1,0,1),repeat=4):
            base=[u-v for u,v in zip(direct,short)]
            path=list(enumerate(base))+list(enumerate(short))
            for j in range(4):
                pos=4
                while pos>j+1:
                    width,steps=path[pos]
                    length_axis,long_steps=path[pos-1]
                    assert width==j<length_axis and width!=3
                    assert abs(steps)<=1
                    if long_steps:
                        periods,remainder=divmod(abs(long_steps),64)
                        assert 0<=remainder<64 and periods<=3
                    path[pos-1],path[pos]=path[pos],path[pos-1]
                    pos-=1
                assert path[j][0]==path[j+1][0]==j
                path[j:j+2]=[(j,path[j][1]+path[j+1][1])]
            assert path==list(enumerate(direct))
            tests+=1
    return tests


def moving_grid():
    def weights(t,n,last):
        u=n//64
        seq=range(max(0,t-u),min(last,t+u)+1)
        return {x:F(1,len(seq)) for x in seq}
    count=0
    for n in (64,65,127,129,197,257,512):
        last=n*2
        for t in range(last):
            a,b=weights(t,n,last),weights(t+1,n,last)
            assert sum(abs(a.get(x,0)-b.get(x,0)) for x in a.keys()|b.keys())<=F(128,n)
            assert max(abs(x-t) for x in a.keys()|b.keys())<=n//8
            count+=1
        for short in (n,2*n,n+1):
            # Compare full weighted grid stencils at the two seam representatives.
            def stencil(t):
                result = {}
                for v,bar in ((t,1-F(t,short)),(t-short,F(t,short))):
                    for j in range(v-n//64,v+n//64+1):
                        if bar:
                            key=(v,j)
                            result[key]=result.get(key,0)+bar/(2*(n//64)+1)
                return result
            assert stencil(0)==stencil(short)
            assert sum(stencil(short-1).values())==1
    return count


if __name__=='__main__':
    a=powers(F(1,18))
    assert a==powers(F(7,100))
    print('power margins at both endpoints',a)
    print('tail swap words',tail_swaps(),'adjacent grids',moving_grid())
