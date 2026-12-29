"""Finite checks of the #280 three-term construction. Run with python3 -IB."""

from functools import cache
from itertools import product


def mul(u, v):
    r, x, y, z = u
    c, i, j, k = v
    return (r*c-x*i-y*j-z*k, r*i+x*c+y*k-z*j,
            r*j+y*c+z*i-x*k, r*k+z*c+x*j-y*i)


def evaluate(word, letters):
    if len(word) == 1:
        return letters[word[0]]
    m = len(word) // 2
    return mul(evaluate(word[:m], letters), evaluate(word[m:], letters))


def check_point(i, j, steps):
    # Stereographic rational points, including s=0, t=0 and the origin.
    m = 1 << 20
    c, s, t, d = m*m-i*i-j*j, 2*m*i, 2*m*j, m*m+i*i+j*j
    assert c*c+s*s+t*t == d*d and 2*(d-c)*51200**2 <= d
    letters = {1: (c, s, t, 0), 2: (c, s, -t, 0),
               -1: (c, -s, -t, 0), -2: (c, -s, t, 0)}
    word = (1, 1, -2, -1)
    predicted = ((d*d-2*t*t)*d*d, 8*c*s*t*t, 2*c*t*(d*d-4*s*s),
                 2*s*t*(3*d*d-4*s*s-4*t*t))
    den, norm2 = [], []
    for n in range(steps + 1):
        D = d**len(word)
        r, x, y, z = evaluate(word, letters)
        assert (r, x, y, z) == predicted
        assert r > 0 and r*r+x*x+y*y+z*z == D*D
        a, b, h = 2*abs(y), 2*abs(x), 2*abs(z)
        if n % 2:
            a, b = b, a
        v = a*a+b*b+h*h  # squared t_n, denominator D^2
        assert 4*v <= 5*a*a and v*512**2 <= D*D
        if n:
            assert (a, b, h) == next_abs
            assert v <= norm2[-1]*den[-1]**2
        if n == 2:
            assert v*d**12 >= (s*t)**6 * D**2
        if n >= 3:
            ref = norm2[-1]*norm2[-2]*norm2[-3]*den[-3]**2
            assert v <= ref <= 100*v
        den.append(D)
        norm2.append(v)
        next_abs = (2*r*b, b*h, b*a)
        re = D*D-b*b//2
        predicted = ((re, 2*r*x, 2*x*z, -2*x*y) if n % 2 == 0
                     else (re, -2*y*z, 2*r*y, 2*x*y))
        swap = {1: 2, 2: 1, -1: -2, -2: -1}
        word += tuple((-1)**n * swap[k] for k in word)


@cache
def degree(r):
    return 1 if r < 3 else sum(degree(r-i) for i in (1, 2, 3))


def states(r):
    if r >= 3:
        yield from states(r-1)
        for node in states(r-2):
            yield r-1, node
        for node in states(r-3):
            yield r-1, (r-2, node)
    yield r


@cache
def stats(tree):
    if isinstance(tree, int):
        n = degree(tree)
        count = (3*n-1)//2
        return n, count, 4*2**tree + 4*count
    left, right = tree
    a, b, c = stats(left)
    x, y, z = stats(right)
    return a+x, b+y, 2*(c+z) + 4*(b+y)


def ancestors(old, new):
    if isinstance(new, int):
        assert old == (new-1, (new-2, new-3))
        return
    if isinstance(old, int):
        assert new[0] == old and new[1] in (0, 1, 2)
        return
    assert new[0] == old[0]
    yield from ancestors(old[1], new[1])
    yield old[0], old[1], new[1]


def check_tree(level):
    previous, total = None, 0
    for num, tree in enumerate(states(level), 1):
        n, count, length = stats(tree)
        assert n <= degree(level) and count == num and length <= 100*2**level
        if previous is not None:
            last = -1
            for j, (left, old, new) in enumerate(ancestors(previous, tree), 1):
                assert left > last and stats(old)[1]+1 == stats(new)[1]
                assert min(degree(left), stats(old)[0], stats(new)[0]) >= 2**((j-1)//3)
                last = left
                total += 1
        previous = tree
    assert tree == level and 2*num == 3*degree(level)-1
    return num, total


if __name__ == "__main__":
    for i, j in product(range(-5, 6), repeat=2):
        check_point(i, j, 6)
    for r in range(3, 256):
        assert degree(r) <= 9*degree(r-3)
    num, total = check_tree(18)
    print("121 exact rational pairs, 726 word steps, 484 three-term comparisons")
    print(f"{num} states, {total} ancestor checks")
