"""Exact small circles and closed two-sector controls. No upstream imports."""
from collections import defaultdict
from itertools import product
from math import cos, exp, log, prod, sin, sqrt

def slots(mask, n):
    return [j for j in range(n) if mask >> j & 1]

def neighbor_score(vertices, weights):
    if len(vertices) < 2:
        return 0
    edge = [weights[i][j] for i, j in zip(vertices, vertices[1:] + vertices[:1])]
    return sum(edge) - min(edge)

def tiny_runs(n=5):
    """0 cells are unmarked. Marked runs that cross zero remain one block."""
    count = cuts = 0
    masks = [slots(mask, n) for mask in range(2**n)]
    for word in product(range(3), repeat=n):
        block = [0] * n
        start = next((j for j, c in enumerate(word) if not c or c != word[j-1]), 0)
        for b in range(n):
            j = (start+b) % n
            block[j] = j if not b or not word[j] or word[j] != word[j-1] else block[j-1]
        weights = [[word[i] if block[i] == block[j] else 0 for j in range(n)]
                   for i in range(n)]
        value = []
        for vertices in masks:
            labels = [block[i] for i in vertices]
            direct = sum(word[i] for i in labels) - sum(word[i] for i in set(labels))
            value.append(neighbor_score(vertices, weights))
            assert value[-1] == direct
            count += 1
        for groups in product(range(5), repeat=n):
            a, b, c, d = [sum(1 << i for i in range(n) if groups[i] == j)
                          for j in (1, 2, 3, 4)]
            def cmi(left, right, cond):
                return (value[left|right|cond]+value[cond]
                        -value[left|cond]-value[right|cond])
            touched = {lab: {groups[i] for i in range(n) if block[i] == lab}
                       for lab in set(block)}
            def shared(needed):
                return sum(word[lab] for lab, which in touched.items()
                           if needed <= which and 3 not in which)
            pair = cmi(a, b, c)
            assert pair == shared({1, 2})
            assert pair - cmi(a, b, c|d) == shared({1, 2, 4})
            if len(masks[a]) == 1:
                row = weights[masks[a][0]]
                def best(mask):
                    return max((row[i] for i in masks[mask]), default=0)
                assert pair == max(0, best(b) - best(c))
            cuts += 1
    print(f"TP1-6    circular run subsets={count}  mixed assignments={cuts}")

def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]

def mm(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in a]

def mpowers(a, n):
    out = [eye(len(a))]
    for _ in range(n):
        out.append(mm(out[-1], a))
    return out

def tr(m):
    return sum(row[i] for i, row in enumerate(m))

def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for first in range(n+1):
        for rest in compositions(n-first, k-1):
            yield (first, *rest)

def traces(n=7):
    """All path weights and joint marginals are integers before taking logs."""
    W = [[9,2,1],[2,8,1],[1,1,5]]
    p = mpowers(W, n)
    def color(i, j):
        return min(i, j)
    colors = (0, 1)
    q = [mpowers([[W[i][j] * (color(i,j) == c) for j in range(3)]
                  for i in range(3)], n) for c in colors]
    masks = [slots(mask, n) for mask in range(1 << n)]
    joint = [defaultdict(int) for _ in masks]
    rows = []
    for path in product(range(3), repeat=n):
        edges = list(zip(path, path[1:]+path[:1]))
        a = tuple(color(i,j) for i,j in edges)
        mass = prod(W[i][j] for i,j in edges)
        empty = a[0] not in colors or len(set(a)) > 1
        rows.append((path, a, mass, empty))
        for table, subset in zip(joint, masks):
            table[tuple(path[i] for i in subset)] += mass
    Z = tr(p[n])
    ZE = sum(w for _, _, w, e in rows if e)
    assert joint[0][()] == Z == ZE + sum(tr(kernel[n]) for kernel in q)
    tests = 0
    for subset, table in zip(masks[1:], joint[1:]):
        for row, mass in table.items():
            cells = list(zip(subset, row))
            cross = prod(p[(b-a) % n or n][x][y]
                         for (a,x),(b,y) in zip(cells, cells[1:]+cells[:1]))
            assert cross == mass
            tests += 1
    def read(path, mask):
        return joint[mask][tuple(path[j] for j in masks[mask])]
    def tc(path, mask):
        return (log(read(path,mask))+(len(masks[mask])-1)*log(Z)
                -sum(log(read(path,1 << i)) for i in masks[mask]))
    # Interlaced pairs of groups, with and without conditioning.
    mixed = 0
    for path, _, _, _ in rows:
        for a,b,c in ((0b1001,0b10010,0b1100100),
                      (0b10101,0b101010,0),(1,0b100100,0b1011010)):
            raw = (read(path, a|b|c)*read(path,c))/(read(path,a|c)*read(path,b|c))
            assert abs(log(raw)-(tc(path,a|b|c)+tc(path,c)-tc(path,a|c)-tc(path,b|c))) < 3e-13
            mixed += 1
        z = 1
        us = ((1 << 1),(1 << 3),(1 << 5))
        s = sum(us)
        conditional = (log(read(path, s|z))+(len(us)-1)*log(read(path,z))
                       -sum(log(read(path, u|z)) for u in us))
        aggregate = tc(path,s|z)-tc(path,s)
        assert abs(tc(path,s)-sum(tc(path,u|z) for u in us)+aggregate-conditional)<3e-13
    checks = 0
    for k in range(1,4):
        for layout in compositions(n-k, 2*k):
            tests_at = []
            start = 0
            for j in range(k):
                width, gap = layout[2*j]+1, layout[2*j+1]
                tests_at.append((start, width, gap))
                start += width+gap
            by_marks = defaultdict(int)
            for _, a, mass, empty in rows:
                if not empty: continue
                marks = []
                for t, width, gap in tests_at:
                    part = a[t:t+width]
                    if part[0] not in colors or any(x != part[0] for x in part):
                        break
                    marks.append(part[0])
                if len(marks) == k:
                    by_marks[tuple(marks)] += mass
            for marks in product(colors, repeat=k):
                contracted = eye(3)
                for (_, width, gap), mark in zip(tests_at, marks):
                    contracted = mm(mm(contracted, q[mark][width]), p[gap])
                sub = tr(q[marks[0]][n]) if len(set(marks))==1 else 0
                assert tr(contracted)-sub == by_marks[marks]
                checks += 1
    print(f"TP7-10   paths={len(rows)}  mass={Z}  empty={ZE}  marked traces={checks}")
    print(f"PI19/TP3 marginal cells={tests}  interlacings={mixed}  TP21 chain identities={len(rows)}")


def two_heads(bits, nu=3.0, angle=0.63):
    """Strictly positive semigroup with two low modes. No large matrices."""
    N = 2**bits
    groups = (2**(bits//2), N-2**(bits//2))
    m = sqrt(bits)
    T = m*log(N)
    n = 64*bits
    a = T/n
    lam = nu/T
    b = (log(N)-log(1+exp(-nu)))/T
    assert 0 < lam < b
    def heat(t):
        return 1 + exp(-lam*t)+(N-2)*exp(-b*t)
    c = log(heat(1)/heat(2))
    L = log(heat(1))+c
    x, y = cos(angle), sin(angle)
    rotation = [[x,-y],[y,x]]
    def top(steps):
        t = a*steps
        z = exp(-lam*t)
        return [[x*x+z*y*y, (1-z)*x*y],[(1-z)*x*y, y*y+z*x*x]]
    za = exp(-b*a)
    d = [za+(top(1)[j][j]-za)/groups[j] for j in range(2)]
    ZP = heat(T)-sum(groups[j]*d[j]**n for j in range(2))
    def row(widths, gaps, marks):
        assert sum(widths)+sum(gaps)==n
        v = prod(d[j]**w for j,w in zip(marks,widths))
        mass = v * prod(top(r)[i][j] for i,j,r in zip(marks,marks[1:]+marks[:1],gaps))
        if len(set(marks))==1:
            j = marks[0]
            mass += v*(groups[j]-1)*exp(-b*a*sum(gaps)) - groups[j]*d[j]**n
        assert -1e-9 <= mass/ZP <= 1+1e-9
        return mass/ZP
    widths = [round(x/(b*a)) for x in (0.4, 0.6, 0.8)]
    gaps = [0, n//7, n-sum(widths)-n//7]
    reduced = [8,8,8]
    extra = sum(widths)-sum(reduced)
    new_gaps = [*gaps[:2], gaps[-1]+extra]
    error = mismatch = 0.
    for marks in product(range(2), repeat=3):
        diff = row(widths,gaps,marks)-exp(-c*a*extra)*row(reduced,new_gaps,marks)
        j,k = marks[-1],marks[0]
        delta = top(gaps[-1])[j][k]-top(new_gaps[-1])[j][k]
        head = exp(-c*a*sum(widths))*delta/ZP
        head *= prod(top(r)[i][l] for i,l,r in zip(marks,marks[1:],gaps))
        error += abs(diff)
        mismatch += abs(diff-head)
    z = 1+exp(-nu)
    weights = (1/z,exp(-nu)/z)
    label_mass = [sum(weights[p]*rotation[j][p]**2 for p in range(2)) for j in range(2)]
    mark = [min(1,log(groups[j]/label_mass[j])/L) for j in range(2)]
    fprime = [[sum(rotation[j][p]*rotation[j][q]*mark[j] for j in range(2))
               *exp(8*a*(-c+(p+q)*lam/2)) for q in range(2)] for p in range(2)]
    mean = sum(mark[j]*row([8],[n-8],(j,)) for j in range(2))
    predicted_mean = sum(weights[p]*fprime[p][p] for p in range(2))
    def cov(step):
        gaps = [step-8,n-step-8]
        observed = (sum(mark[j]*mark[l]*row([8,8],gaps,(j,l))
                        for j,l in product(range(2), repeat=2))-mean**2)
        ratio = step/n
        predicted = (sum(weights[p]**(1-ratio)*weights[q]**ratio*fprime[p][q]**2
                         for p,q in product(range(2), repeat=2))-predicted_mean**2)
        return observed,predicted
    profile = [cov(t*n//16) for t in range(1,9)]
    assert all(x[0]+1e-9>=y[0] for x,y in zip(profile,profile[1:]))
    assert all(x[0]+z[0]+1e-9>=2*y[0] for x,y,z in zip(profile,profile[1:],profile[2:]))
    assert profile[-1][0]>=-1e-9
    late = max(abs(r-s) for r,s in profile[3:])
    if bits >= 128:
        assert error <= 0.1/bits and mismatch < 1e-8 and late < 1e-7
    print(f"heads    bits={bits:3}  compress_L1={error:.2e}  after_shift={mismatch:.2e}  macro_cov_err={late:.2e}"
          f"  cov(T/4)={profile[3][0]:.7f}  cov(T/2)={profile[-1][0]:.7f}")

def main():
    tiny_runs()
    traces()
    for bits in (32,64,128,256,512):
        two_heads(bits)
    print("PASS")

if __name__ == "__main__":
    main()

