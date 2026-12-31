"""Finite algebra and lattice checks for RateBridge287. No Wilson sampling."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import ceil, log2, pi
import numpy as np

rng = np.random.default_rng(287163)
one = np.array([1., 0., 0., 0.])
norm = np.linalg.norm
totals = Counter()


def quat(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return np.array((a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e))


def adj(value):
    return value * (1., -1., -1., -1.)


def rotate(value, vector):
    return quat(quat(value, vector), adj(value))


def random_unit():
    q = rng.normal(size=4)
    return q / norm(q)


def exponential(x):
    y = norm(x)
    return one * np.cos(y) + np.sinc(y/pi) * x


def multiply(items):
    result = one
    for item in items:
        result = quat(result, item)
    return result


def rectangles():
    for length in range(1, 50):
        height = ceil(log2(length))
        padded = 2 ** height
        for run in range(8):
            seq = [random_unit() for _ in range(length)]
            tgt = [random_unit() if run % 2 else
                   quat(exponential(np.r_[0., rng.normal(size=3)*.01]), q)
                   for q in seq]
            if run == 1:
                tgt[:] = [-seq[0]] + seq[1:]
            dq = multiply(tgt)-multiply(seq)
            assert norm(dq) <= 2+2e-14
            # Shifted mean after Gaussian completion, divided by v in RB7.
            assert norm(2*dq) <= 4+5e-14
            err = norm(2*multiply([(a+b)/2 for a,b in zip(seq,tgt)])
                       -multiply(seq)-multiply(tgt))
            bound = 0.
            for depth in range(1, height+1):
                width = padded >> depth
                for start in range(0, length, width):
                    a = seq[start:start+width]
                    b = tgt[start:start+width]
                    bound += norm(multiply(a)-multiply(b))**2/4
                    child = 2**ceil(log2(len(a)))
                    assert Fraction((1 << depth)*child, padded) <= 1
                    totals['RB6 children'] += 1
            assert err <= bound + 2e-13
            totals['RB6 roots'] += 1
    # RB2a. Each pair of residues gives disjoint normal step segments.
    # Inside a segment, initial paths have no common edge.
    for a,b in product(range(1, 7), repeat=2):
        seen = set()
        groups = set()
        for x,y,z in product(range(-4, 13), range(-5, 14), range(3)):
            label = (x % a, y % b)
            groups.add(label)
            for i in range(a):
                for j in range(b):
                    key = label+(x+i,y+j,z)
                    assert key not in seen
                    seen.add(key)
            totals['RB11 rectangles'] += 1
        assert len(groups) == a*b
        totals['RB11 grouped cells'] += len(seen)


def step(v, d, shift):
    w = list(v)
    w[d] += shift
    return tuple(w)


def path(v, w, dims=range(4)):
    edges = []
    for d in dims:
        diff = w[d] - v[d]
        sign = 1 if diff > 0 else -1
        for _ in range(abs(diff)):
            new = step(v, d, sign)
            edges.append(((v if sign == 1 else new, d), sign))
            v = new
    assert v == w
    return edges


def flip(edges):
    return [(edge, -sign) for edge, sign in edges[::-1]]


def snap(v, residue, modulus):
    return tuple(x-(x-r) % modulus for x,r in zip(v,residue))


def check_snap():
    for b in [1, 2, 4, 8, 16, 32, 64, 128]:
        for x in range(-17,18):
            hits = Counter()
            for z in range(2*b):
                near = x-(x-z) % (2*b)
                far = x+b-(x+b-z) % (2*b)
                hits[far-near] += 1
                totals['coalescence residues'] += 1
            assert hits == {0:b,2*b:b}
    # Rebuild the two stair paths and cancel the comparison rectangles.
    for _ in range(128):
        v = tuple(map(int, rng.integers(-40, 40, 4)))
        for d in range(4):
            u = step(v,d,1)
            for j in range(7):
                b = 2**j
                res = rng.integers(0,2*b,4)
                nv, nu = snap(v,res,2*b), snap(u,res,2*b)
                assert u == step(v,d,b)
                gap = nu[d]-nv[d]
                assert gap in (0, 2*b) and nu == step(nv,d,gap)
                residual = Counter()
                for key, value in (path(v,u)+path(u,nu)+path(nu,nv)
                                   +flip(path(v,nv))):
                    residual[key] += value
                for l in range(4):
                    if l == d:
                        continue
                    base = tuple(nv[w] if w<l else v[w] for w in range(4))
                    top = step(base,d,b if l<d else gap)
                    dist = nv[l]-v[l]
                    p, q = step(base,l,dist), step(top,l,dist)
                    for key,value in (path(base,top)+path(top,q)
                                      +path(q,p)+path(p,base)):
                        residual[key] -= value
                assert all(not z for z in residual.values())
                totals['RB14 stair comparisons'] += 1
                if not gap:
                    break
                v,u = nv,nu
            v = tuple(map(int, rng.integers(-40, 40, 4)))


def order(key):
    v,d = key
    j,t,y,z = v
    # Within each j, t-links precede x-links.
    return j, 0 if d == 1 else 1, t, y, z


def transport_path(v, s):
    j,t,y,z = v
    if s < 128:
        return path((0,0,y,z),v,(1,0))
    h = s//64
    w = v
    backward = []
    b = 1
    while b < h:
        nw = snap(w, rng.integers(0,2*b,4),2*b)
        backward += path(w,nw)
        w = nw
        b *= 2
    early = []
    cur = (0,0,w[2],w[3])
    u = 1
    while u <= h:
        nxt = (int(rng.integers(u)), int(rng.integers(u)),w[2],w[3])
        early += path(cur,nxt,(0,1))
        cur = nxt
        u *= 2
    early += path(cur,w,(1,0))
    return early + flip(backward)


def test_triangular():
    data = {}
    # Each path is sampled independently. A mean of admissible paths
    # always has the same triangular order.
    for s in [1, 2, 4, 16, 64, 128, 256, 512, 1024]:
        for _ in range(12):
            j = int(rng.integers(max(0,s//2-2),2*s+3))
            t = int(rng.integers(-2*s,2*s+1))
            v = (j,t,0,0)
            for d in (0,1):
                if not j and d == 1:
                    continue
                key = (v,d)
                seq = transport_path(v,s)
                for e,_ in seq:
                    if e[1]<2 and (e[0][0] or not e[1] or e[0][1]==0):
                        assert order(e) < order(key)
                    totals['RB16 predecessor tests'] += 1
                data[key] = seq
    for j in range(8):
        for t in range(-5,6):
            for d in (0,1):
                if j or not d or t == 0:
                    v = (j,t,0,0)
                    data[(v,d)] = transport_path(v,1)
    # Reconstruct actual changed links. All unlisted links are fixed.
    table = defaultdict(random_unit)
    axes = {e:np.r_[0.,rng.normal(size=3)]/20 for e in data}
    def velocity(e, records):
        line = multiply(records[k] if a == 1 else adj(records[k])
                        for k,a in data[e])
        return rotate(adj(line),axes[e])
    moved = {e:quat(exponential(-velocity(e,table)),table[e]) for e in data}
    recovered = {**table, **moved}
    for e in sorted(data, key=order):
        recovered[e] = quat(exponential(velocity(e,recovered)), recovered[e])
        assert norm(table[e]-recovered[e]) < 2e-12
        totals['RB16 recovered links'] += 1


def face_test():
    for run in range(384):
        axis = np.r_[0.,rng.normal(size=3)]/4
        c = rng.uniform(-.4,.4,4)
        if run % 4:
            c[-1] = -sum(c[:3])
        rem = rng.normal(size=(4,4))*10**(-1-run%7)
        rem[:,0] = 0
        vel = c[:,None]*axis+rem
        wall = exponential(np.r_[0.,rng.normal(size=3)]*10**(-(run//4)%4-3))
        m = sum(norm(x) for x in vel)+sum(abs(c))*norm(axis)
        n = abs(sum(c))*norm(axis)+sum(norm(x) for x in rem)
        loss = norm(wall-one)**2/2
        for r in (-1., -.25, 0., .5, 1.):
            factors = [exponential(r*x) for x in vel]
            vec = [rotate(multiply(factors[:i]),x) for i,x in enumerate(vel)]
            sp = sum((quat(vec[i],vec[j])-quat(vec[j],vec[i])
                      for i in range(4) for j in range(i+1,4)),np.zeros(4))
            ss = sum(vec)
            w = multiply(factors+[wall])
            value = quat(sp+quat(ss,ss),w)
            direct = np.zeros(4)
            for i,j in product(range(4),repeat=2):
                seq = factors.copy()
                seq[i] = quat(vel[i],seq[i])
                seq[j] = quat(vel[j],seq[j])
                direct += multiply(seq+[wall])
            assert norm(value-direct)<1e-12
            assert abs(value[0]) <= 10000*(n*n+m*m*loss)+1e-12
            totals['RB17 derivatives'] += 1


def centers():
    for radius in range(2,65):
        harmonic = [Fraction(0)]
        for i in range(1,radius+1):
            harmonic.append(harmonic[-1]+Fraction(1,i))
        f = [1-q/harmonic[-1] for q in harmonic]
        assert f[0]==1 and f[-1]==0 and pi*float(max(f)) == pi
        crosses = Counter()
        for x,y in product(range(-radius,radius+1), repeat=2):
            for i,j in ((x+1,y),(x,y+1)):
                a,b = max(abs(x),abs(y)),max(abs(i),abs(j))
                if a!=b and max(a,b)<=radius:
                    crosses[min(a,b)] += 1
        assert all(crosses[i]==8*i+4 for i in range(radius))
        energy = sum(n*(f[i+1]-f[i])**2 for i,n in crosses.items())
        assert 4 <= energy*harmonic[-1] <= 8
        switch = next(i for i in range(radius) if f[i] > Fraction(1,2) >= f[i+1])
        angle = pi*float(f[switch]-f[switch+1])
        assert abs(2*np.sin(angle/2))**2 + abs(2*np.cos(angle/2))**2 < 4+1e-12
        if radius >= 16:
            assert 2*np.cos(angle/2) > 1.7
        totals['harmonic center tests'] += 1
    for count in range(1,50):
        g = np.tile(-one,(count,1))
        assert norm(g[1:]-g[:-1])==0
        assert not np.any(np.arccos(-g[:,0]))
        assert abs(np.sum(np.arccos(g[:,0])**2)-count*pi*pi)<1e-11
        totals['whole-layer sign tests'] += 1


def fourier_tail():
    for m, n in product((5, 19, 44), (8, 16, 32)):
        for _ in range(6):
            data = rng.uniform(0, pi, (m,n))
            mirrored = np.concatenate((data,data[::-1,:]))
            mirrored = np.concatenate((mirrored,mirrored[:,::-1]),axis=1)
            spectral = np.fft.fft2(mirrored, norm="forward")
            assert abs(np.sum(abs(spectral)**2)-np.mean(data**2)) < 1e-12
            a = np.fft.fftfreq(2*m)[:,None]
            b = np.fft.fftfreq(2*n)[None,:]
            laplacian = 4*(np.sin(pi*a)**2+np.sin(pi*b)**2)
            energy = sum(np.sum(np.diff(data,axis=i)**2) for i in (0,1))
            assert abs(m*n*np.sum(abs(spectral)**2*laplacian)-energy) < 2e-10
            freq2 = (2*m*a)**2+(2*n*b)**2
            for k in (1,3,7,13,21,40):
                low = np.fft.ifft2(spectral*(freq2<=k*k), norm="forward").real
                high = mirrored-low
                radius = (abs(spectral[0,0])+
                          np.sqrt(np.sum(abs(spectral)**2*freq2)*
                                  np.sum(1/freq2[(freq2>0)&(freq2<=k*k)])))
                assert np.max(abs(low)) <= radius+1e-12
                assert np.mean(high**2)*k*k <= np.sum(abs(spectral)**2*freq2)+1e-10
                assert np.sum(mirrored[mirrored>2*radius]**2) <= 4*np.sum(high**2)+1e-11
                totals["RB9 Fourier cutoffs"] += 1


if __name__ == '__main__':
    rectangles()
    check_snap()
    test_triangular()
    face_test()
    centers()
    fourier_tail()
    for key,val in totals.items():
        print(key,val)
    print('all checks passed')
