"""Exact checks for the grouped entropy bounds. No Wilson simulation."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product


def rank(bits):
    pivots = {}
    for vector in bits:
        while vector:
            top = vector.bit_length()
            if top not in pivots:
                pivots[top] = vector
                break
            vector ^= pivots[top]
    return len(pivots)


def mi(left, right, base=()):
    return rank(base + left) + rank(base + right) - rank(base) - rank(base + left + right)


def grouped(p, q, copies):
    word = tuple(1 << j for j in range(p * q))
    rows = [word[i*q:(i+1)*q] for i in range(p)]
    cols = [word[j::q] for j in range(q)]
    slots = iter(1 << j for j in range(p*q, (2*copies+1)*p*q))
    xs, fronts = [], [() for _ in rows + cols]
    for _ in range(copies):
        keys = ()
        for t, group in enumerate(rows + cols):
            mask = tuple(next(slots) for _ in group)
            keys += mask
            fronts[t] += tuple(bit ^ pad for bit, pad in zip(group, mask))
        xs.append(keys)
    ys, zs = fronts[:p], fronts[p:]
    x_all, y_all, z_all = sum(xs, ()), sum(ys, ()), sum(zs, ())
    assert rank(x_all) == rank(y_all + z_all) == 2*copies*p*q
    assert mi(word, x_all) == mi(word, y_all + z_all) == 0
    assert mi(word, x_all + y_all + z_all) == p*q
    for x, y, z in product(xs, ys, zs):
        assert mi(y, sum((v for v in ys if v != y), ()), x) == 0
        assert mi(z, sum((v for v in zs if v != z), ()), x + y) == 0
        assert mi(word, x + y + z) == p + q - 1
    # The stronger X estimate given ALL y walls would have a nonzero cost.
    assert mi(xs[0], xs[1], y_all) == p*q
    return copies*p*q


def cap_check():
    count = 0
    for p, q in product(range(2, 9), repeat=2):
        cost = max(1-F(1,q), 1-F(q-1,p*q))
        for values in combinations_with_replacement((-1, 0, 1, 3, 4, 5, 11), p):
            good = [max(0, x) for x in values if x <= 4]
            bad = p - len(good)
            bill = sum(min(4, max(0, x)) for x in values)
            ordinary = q*sum(good) - (q-1)*max(good, default=0) + 4*(q-1)*bad
            short = q*sum(good) + 4*(q-1)*bad
            assert ordinary <= q*cost*bill
            assert short <= q*bill
            count += 1
    return count


def geometry():
    width = 256
    count = 0
    # p, delta, y arm length, short rectangles
    for p, delta, r, short in [(4,64,64,False), (8,28,28,False),
                                (32,24,8,False), (32,24,3,True)]:
        pitch = width // p
        assert r <= min(delta, pitch)
        if short:
            assert r < delta and 2*r < pitch
        for off in range(0,width,pitch):
            for start, step in product(range(width), (0,1)):
                support = [((start+j-off) % width) for j in (0,step)]
                inside = all(delta <= t <= width-delta for t in support)
                if inside:
                    assert all(r <= t <= width-r for t in support)
                    if short:
                        assert all(r < t < width-r for t in support)
                count += 1
    return count


if __name__ == "__main__":
    print("grouped triples", sum(grouped(p,q,n) for p,q,n in [(2,2,3), (4,4,5), (8,4,3)]))
    print("clipped lists", cap_check(), "closed edge supports", geometry())
    for p in (4,8,32):
        q = 4
        k = (1-F(1,p))*(1-F(1,q))
        c = max(1-F(1,q), 1-F(q-1,p*q))
        print("p, kappa, full fee, bridge factor", p, k, c, 4/k)
    assert F(1,2)*(F(9,16)+F(21,32)) == F(39,64)
    assert F(13,16)+F(1,2)*F(3,8) == 1
