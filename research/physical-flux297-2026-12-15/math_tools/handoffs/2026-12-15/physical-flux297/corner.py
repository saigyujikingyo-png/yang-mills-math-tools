"""Rank checks for the binary flow example in Review.md. Standard library only."""

from collections import defaultdict


def basis(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length() - 1
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return pivots


def reduce_row(row, pivots):
    out = 0
    while row:
        k = row.bit_length() - 1
        if k in pivots:
            row ^= pivots[k]
        else:
            out |= 1 << k
            row ^= 1 << k
    return out


def cmi_bits(first, second, given):
    pivots = basis(given)
    u = [reduce_row(row, pivots) for row in first]
    v = [reduce_row(row, pivots) for row in second]
    return len(basis(u)) + len(basis(v)) - len(basis(u + v))


def gadget(n, a):
    """Each returned row is a linear form on independent fair bits."""
    rows = defaultdict(list)
    p = [1 << k for k in range(n)]
    bit = n
    for k in range(n):
        rows[a, a, k, 't'].append(p[k])
        for left, bottom in ((0, 0), (1, 0), (0, 1)):
            source = p[k] if left or bottom else p[k] ^ p[(k + 1) % n]
            at = defaultdict(list)
            pivots = {}
            forms = {}
            for i in range(left, a + 1):
                for j in range(bottom, a + 1):
                    v = i, j
                    for u in ((i - 1, j), (i, j - 1)):
                        if u[0] < left or u[1] < bottom:
                            continue
                        edge = (u, v)
                        at[u].append(edge)
                        at[v].append(edge)
                        if u[0] < i and j > bottom:
                            pivots[v] = edge
                        else:
                            forms[edge] = 1 << bit
                            bit += 1
            for v in sorted(pivots, reverse=True):
                value = source if v == (a, a) else 0
                for edge in at[v]:
                    if edge != pivots[v]:
                        value ^= forms[edge]
                forms[pivots[v]] = value
            for v, edges in at.items():
                check = 0
                for edge in edges:
                    check ^= forms[edge]
                    rows[v[0], v[1], k, 'z'].append(forms[edge])
                if v in pivots:
                    assert check == (source if v == (a, a) else 0)
    return rows, p


def main():
    n, m = 40, 2
    w = n // m
    q = w // 4
    a, delta = q - 1, 2
    assert 0 < delta < w / 8 and delta <= a < q
    rows, p = gadget(n, a)
    xy = defaultdict(list)
    xwall, ywall = defaultdict(list), defaultdict(list)
    for (i, j, k, axis), value in rows.items():
        xy[i, j].extend(value)
        xwall[i].extend(value)
        ywall[j].extend(value)
    # A terminal on a wall is public. Terminals outside have no z record.
    # Other placements are parametrized by distances to the two lower walls.
    hits, edge_hits = [], []
    for dx in range(1, w):
        for dy in range(1, w):
            c, d = a - dx, a - dy
            h = [row for (i, j), group in xy.items()
                 if (i == c and j >= d) or (j == d and i >= c)
                 for row in group]
            amount = cmi_bits([p[0]], [p[q], p[-q]], h)
            assert amount == int(c == d == 0), (dx, dy, amount)
            if amount:
                hits.append((dx, dy))
                if min(dx, w - dx, dy, w - dy) < delta:
                    edge_hits.append((dx, dy))
    assert not edge_hits
    # Every x or y cut leaving the terminal private gives zero z score.
    for axis in (xwall, ywall):
        for c in range(a):
            assert cmi_bits([p[0]], [p[q], p[-q]], axis[c]) == 0
        # With an omitted column or row, opposite full bands are independent.
        for missing in range(1, a):
            low = sum((axis[i] for i in range(missing)), [])
            high = sum((axis[i] for i in range(missing + 1, a + 1)), [])
            assert cmi_bits(low, high, []) == 0
    # Aligned x side. All the relevant y walls are restricted to the strip.
    q2 = []
    for r in range(1, q + 1):
        amount = cmi_bits(ywall[0], ywall[r] + ywall[n - r], xwall[0])
        q2.append(amount)
    # Adjacent walls also see duplicated incidences of the same flow edges.
    assert q2[0] >= n - 1 and q2[1:] == [n - 1] * (q - 2) + [0], q2
    print(f"n={n}, M={m}, w={w}, q={q}, a={a}, delta={delta} mesh steps")
    print(f"z CMI positive at {hits} among {(w - 1)**2} placements, 1 bit per copy")
    print(f"central collar positive at {edge_hits}")
    print(f"two-wall CMI in bits at r=1,...,{q} for aligned gadget: {q2}")
    print("single-side z tests and all omitted x/y strip checks passed")


if __name__ == "__main__":
    main()
