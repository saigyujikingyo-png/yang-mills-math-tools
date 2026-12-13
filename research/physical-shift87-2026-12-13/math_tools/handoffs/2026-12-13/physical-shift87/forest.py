"""Small combinatorial tests only. FOREST.md supplies the analytic argument."""
from collections import Counter
from itertools import combinations, product


def fields():
    choices = {}

    def step():
        if len(choices) == 16:
            yield tuple(choices[x] for x in range(16))
            return
        x = next(x for x in range(16) if x not in choices)
        for i in range(4):
            y = x ^ (1 << i)
            if y in choices:
                continue
            if any(choices.get(x ^ (1 << j)) == i for j in range(4) if j != i):
                continue
            choices[x] = choices[y] = i
            yield from step()
            del choices[y], choices[x]

    yield from step()


def geometry():
    count = 0
    for f in fields():
        assert set(Counter(f).values()) == {4}
        for x, (i,j) in product(range(16), combinations(range(4),2)):
            assert f[x] == f[x ^ (1 << f[x])]
            assert sum([f[x] == i, f[x] == j, f[x ^ (1<<i)] == j,
                        f[x ^ (1<<j)] == i]) == 1
        count += 1
    assert count > 0
    for n in (2,4,6,8):
        pitch = n+2
        translations = list(product(range(0,pitch,2), repeat=4))
        inner = set(product(range(n), repeat=4))
        for r in product(range(2), repeat=4):
            covered, seen = 0, set()
            for t in translations:
                x = tuple((r[i]-t[i]+1)%pitch-1 for i in range(4))
                assert x not in seen
                seen.add(x)
                covered += x in inner
            assert covered == (n//2)**4
            assert seen == set(product(*(range(-i,n+1,2) for i in r)))
    return count


def membrane(p,L):
    # plane xy at fixed x and y, copied over all z,t.
    # dc on an interval of y links translates the sheet by any number of cells.
    def sheet(x,y,shift):
        return int(x == shift and y == 0)
    for shift in range(1,L):
        def cochain(x,y):
            return int(1 <= x <= shift and y == 0)
        for x,y in product(range(L), repeat=2):
            assert (sheet(x,y,0)-sheet(x,y,shift)-cochain((x+1)%L,y)
                    +cochain(x,y))%p==0
    for u,v in product(range(p),repeat=2):
        values = {(x,y): (u*sheet(x,y,0)+v*sheet(x,y,L//2))%p
                  for x,y in product(range(L), repeat=2)}
        assert sum(values.values())%p==(u+v)%p
        assert all(not (sheet(x,y,0) and sheet(x,y,L//2)) for x,y in values)
    # In a cyclic extension a section is determined by the image of 1.
    assert not any((p*r)%(p*p)==0 for r in range(1,p*p,p))
    assert all((p*r[0]%p,p*r[1]%p)==(0,0) for r in product(range(p), repeat=2))


def check():
    n = geometry()
    for p in (2,3,5,7,11):
        membrane(p,12)
    print("parity line fields",n,"translated sheets, split and nonsplit covers",5)


if __name__=="__main__":
    check()
