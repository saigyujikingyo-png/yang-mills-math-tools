"""Two exact checks of the staggered time cut. All traces are unnormalized."""
from functools import lru_cache
from itertools import product
import numpy as np


def bit(word, index):
    return (word >> index) & 1


@lru_cache(None)
def between(width, y, vflip, yflip, coupling):
    # Even rows have v=2i, odd rows v=2i+1. A direct edge reaches
    # i or i-1. Twists are imposed when a real bond crosses the cut.
    rows = 1 << (width*y)
    mag = []
    mat = []
    for s in range(rows):
        score = 0
        for i, j in product(range(width), range(y)):
            a = bit(s, i*y+j)
            b = bit(s, i*y+(j+1) % y) ^ ((j+1 == y) & yflip)
            score += int(a == b)
        mag.append(coupling**score)
        row = []
        for t in range(rows):
            cnt = 0
            for i, j in product(range(width), range(y)):
                u = bit(s, i*y+j)
                cnt += int(u == bit(t, i*y+j))
                cnt += int(u == (bit(t, ((i-1) % width)*y+j) ^ ((i == 0) & vflip)))
            row.append(coupling**cnt)
        mat.append(row)
    L = np.asarray(mat, dtype=object)
    weight = np.asarray(mag, dtype=object).reshape(-1, 1)
    return (weight*L) @ (weight*L.T)


def staggered(length, width, y, seam, coupling, dual):
    assert length % 2 == 0
    total = 0
    for f, g in product(range(1+dual), repeat=2):
        rows = between(width, y, f, g, coupling)
        power = np.linalg.matrix_power(rows, length//2)
        for s in range(len(power)):
            tgt = 0
            for i, j in product(range(width), range(y)):
                b, k = divmod(i-seam, width)
                val = bit(s, k*y+j) ^ ((b % 2) & f)
                tgt |= val << (i*y+j)
            total += power[s, tgt]
            if dual:
                total += power[s, tgt ^ (len(rows)-1)]
    # Gauge dual surface sum includes every twist. A simultaneous
    # inversion produces the same set of dual bonds twice.
    assert total % (1+dual) == 0
    return int(total//(1+dual))


def rectangular(t, x, y, h, coupling, dual):
    v = t*x*y
    assert v <= 18
    def site(i, j, k):
        a, i = divmod(i, t)
        b, j = divmod(j-a*h, x)
        c, k = divmod(k, y)
        return (i*x+j)*y+k, (a % 2)+2*(b % 2)+4*(c % 2)
    bonds = []
    for i, j, k in product(range(t), range(x), range(y)):
        s = site(i, j, k)[0]
        for p in [site(i+1, j, k), site(i, j+1, k), site(i, j, k+1)]:
            bonds.append((s, *p))
    words = np.arange(1 << (v-dual), dtype=np.int64)
    total = 0
    for m in range(1 << (3*dual)):
        count = np.zeros_like(words)
        for i, j, tag in bonds:
            count += 1 - (((words >> i) ^ (words >> j) ^ (m & tag).bit_count()) & 1)
        total += sum(int(c)*coupling**i for i, c in enumerate(np.bincount(count)))
    return total


def gauge_hightemp(t, x, y, h):
    """Independent 3D Z/2 Wilson check, expanding in closed plaquette sets."""
    v = t*x*y
    def index(pt):
        i, j, k = pt
        a, i = divmod(i, t)
        return (i*x + (j-a*h) % x)*y + k % y
    # As each plaquette enters, do Gaussian elimination on its boundary.
    basis, kernel = {}, []
    p = 0
    for point in product(range(t), range(x), range(y)):
        i = index(point)
        for alpha, beta in [(0, 1), (1, 2), (2, 0)]:
            def shift(d):
                q = list(point)
                q[d] += 1
                return index(q)
            boundary = ((1 << (3*i+alpha)) ^ (1 << (3*i+beta)) ^
                        (1 << (3*shift(alpha)+beta)) ^ (1 << (3*shift(beta)+alpha)))
            u = 1 << p
            p += 1
            while boundary:
                j = boundary.bit_length()
                if j not in basis:
                    basis[j] = (boundary, u)
                    break
                b, val = basis[j]
                u ^= val
                boundary ^= b
            if not boundary:
                kernel.append(u)
    assert len(kernel) == v+2
    powers = [3**(p-i) for i in range(p+1)]
    total, w = powers[0], 0
    for i in range(1, 1 << len(kernel)):
        w ^= kernel[(i & -i).bit_length()-1]
        total += powers[w.bit_count()]
    return total


def check():
    count, gauge, changed = 0, 0, 0
    first = None
    for t, x, h in product(range(1, 10), range(2, 13), range(-9, 11)):
        length = t+h
        if length <= 0 or length % 2 or x % length:
            continue
        width = t*x//length
        if t*x > 18 or width > 7:
            continue
        seam = (h-t)//2
        for y in (1, 2):
            if t*x*y > 18 or width*y > 7:
                continue
            # First a spin identity, then the actual gauge theory via 3D duality.
            for dual, c in [(0, 2), (1, 3)]:
                a = rectangular(t, x, y, h, c, dual)
                z = staggered(length, width, y, seam, c, dual)
                assert z == a, (t, x, h, y, c, z, a)
                count += 1
                if dual:
                    assert z == gauge_hightemp(t, x, y, h)
                    gauge += 1
                if seam % width:
                    blank = staggered(length, width, y, 0, c, dual)
                    if blank != z:
                        changed += 1
                        if dual and y == 2 and h and t >= 2 and first is None:
                            first = (t, x, y, h, z, blank)
    assert changed and gauge and first
    print("staggered traces", count, "Wilson surfaces", gauge,
          "changed by dropping the seam", changed, "example", first)


if __name__ == "__main__":
    check()
