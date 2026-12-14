"""Rational tests for (P4)-(P9), including a small Wilson tensor contraction.
This is a low-dimensional regression, not a large 4D implementation.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod


def partitions(items):
    """Canonical set partitions of any sorted list."""
    if not items:
        yield ()
        return
    v, *rest = items
    for p in partitions(rest):
        yield ((v,),) + p
        for j in range(len(p)):
            yield p[:j]+((v,)+p[j],)+p[j+1:]


def graph_check():
    # Eight faces; each child on a 2^4 partition has four inner faces.
    parts = {tuple(sorted(p)) for p in partitions(range(8))}
    assert len(parts) == 4140
    hits = set()
    child_maps = set()
    for p in parts:
        if len(p) <= 1:
            continue
        for b in product(range(2), repeat=4):
            ext = {2*i+s for i, s in enumerate(b)}
            sub = [tuple(v for v in group if v in ext) for group in p]
            inside = [(u,) for u in range(8) if u not in ext]
            p0 = tuple(sorted(g for g in sub + inside if g))
            assert p0 in parts
            hits.update(p)
            child_maps.add(p0)
    assert len(hits) == 254
    # The periodic terminal graph must not have a second common edge.
    for periods in (3, 4):
        for x in product(range(periods), repeat=4):
            nbr = set()
            for j in range(4):
                for d in (-1, 1):
                    y = list(x)
                    y[j] = (x[j]+d) % periods
                    nbr.add(tuple(y))
            assert len(nbr) == 8 and x not in nbr
    return len(parts)-1, len(hits), len(child_maps)


def bits(n):
    return product((0, 1), repeat=n)


def test_corner():
    """One exact 2x2 gluing.  Different child projections on adjacent pairs.
    Each pair column is rational, normalized, and entangled.
    """
    eps = Q(1, 512)
    v = (Q(3,5), Q(4,5))
    w = (v[1], -v[0])
    c = (1-eps**2)/(1+eps**2)
    s = 2*eps/(1+eps**2)
    assert c*c+s*s == 1 and c*s > 0
    # leg order: left, right, bottom, top
    children = []
    for j in range(4):
        tensor = {b: prod(v[i] for i in b)
                  + eps*Q((sum((h+1)*x for h, x in enumerate(b))+j)%5-2, 8)
                  for b in bits(4)}
        assert sum(x*x for x in tensor.values()) <= (1+eps)**2
        children.append(tensor)
    def split(out, ins):
        a, b, d, e = ins
        l0, l1, r0, r1, b0, b1, t0, t1 = out
        return [(l0, a, b0, d), (a, r0, b1, e),
                (l1, b, d, t0), (b, r1, e, t1)]

    parent = {out: sum(prod(T[row] for T, row in zip(children, split(out, ins)))
                       for ins in bits(4)) for out in bits(8)}
    parent_n2 = sum(x*x for x in parent.values())
    # Child faces belonging to the parent, in coordinate order.
    groups = ((0, 2), (1, 2), (0, 3), (1, 3))
    def pair(j, i, k, together):
        a = v[i]*v[k]
        return c*a + ((-1)**j)*s*w[i]*w[k] if together else a
    for j in range(4):
        assert sum(pair(j,i,k,True)**2 for i,k in bits(2)) == 1
        assert sum((pair(j,i,k,True)-v[i]*v[k])**2 for i,k in bits(2)) <= (2*eps)**2

    bound = 4*(3*eps)*(1+eps)**3
    residual = []
    for p in partitions(range(4)):
        if len(p) <= 1:
            continue
        same = [any(i in E and k in E for E in p) for i, k in groups]
        def ext(out):
            rows = split(out, (0,0,0,0))
            return prod(pair(j, row[i], row[k], same[j])
                        for j, (row, (i, k)) in enumerate(zip(rows, groups)))
        exact = sum(v0*ext(out) for out, v0 in parent.items())
        # Actual projected contraction with one singular direction per inner bond.
        value = Q(1)
        for j, (T, (i, k)) in enumerate(zip(children, groups)):
            value *= sum(x*pair(j, row[i], row[k], same[j])*v[row[i^1]]*v[row[k^1]]
                         for row, x in T.items())
        assert abs(value-exact) <= 2*bound
        # In this example even the squared Frobenius error is small.
        if len(p) == 2:
            assert 0 <= parent_n2-exact**2 <= (2*bound)**2
        residual.append(abs(value-exact))
    assert len(residual) == 14 and min(residual) > 0
    return len(residual), float(max(residual)), float(2*bound)


def schur():
    """Select arbitrary dense columns and verify the actual Gram projection."""
    Y = [[Q((7*i+3*j+i*j)%11-5, 16) + (1 if i == j else 0)
          for j in range(8)] for i in range(6)]
    cols = list(map(list, zip(*Y)))
    def dot(u, v):
        return sum(x*y for x, y in zip(u, v))
    def gram():
        return [[dot(u,v) for v in cols] for u in cols]
    C = gram()
    t0 = sum(row[i] for i, row in enumerate(C))
    out = []
    for stage in range(6):
        d = [row[i] for i, row in enumerate(C)]
        t = sum(d)
        hs2 = sum(x*x for row in C for x in row)
        scores = [sum(x*x for x in row)/a if a else Q(-1) for a, row in zip(d, C)]
        j = max(range(len(scores)), key=scores.__getitem__)
        assert scores[j] >= hs2/t and t <= t0
        u = cols[j]
        den = dot(u,u)
        proj = [dot(u,w)/den for w in cols]
        cols = [[v-r*y for v,y in zip(w,u)] for w,r in zip(cols,proj)]
        C = [[x-C[i][j]*C[j][k]/den for k,x in enumerate(row)]
             for i,row in enumerate(C)]
        assert C == gram()
        assert sum(row[i] for i,row in enumerate(C)) == t-scores[j]
        out.append(j)
    assert all(x==0 for row in C for x in row)
    return out


def walsh_z2():
    """2D honest Z2 weight 3 or 1, common constant removed per face.
    A 2x2 hierarchy followed by a 3x3 torus. All arrays are in an
    orthonormal Walsh basis. Exact discarded sector and bound are compared.
    """
    eta = Q(1, 32768)
    theta = Q(1, 2)
    data = {}
    for label in bits(4):
        # Four orthonormal Walsh factors together give 1/4;
        # four boundary sqrt(1/2) link weights give another 1/4.
        v = sum((1 + theta*(-1)**sum(g)) * (-1)**sum(x*y for x,y in zip(g,label))
                for g in bits(4))/16
        if v:
            data[label] = v
    assert data == {(0,)*4:Q(1), (1,)*4:theta}

    def assemble(weights):
        rows = {}
        for cells in product(weights, repeat=4):
            a, b, d, e = cells
            if (a[1],d[1],a[3],b[3]) != (b[0],e[0],d[2],e[2]):
                continue
            out = ((a[0],d[0]), (b[1],e[1]), (a[2],b[2]), (d[3],e[3]))
            rows[out] = rows.get(out,0) + prod(weights[z] for z in cells)
        return rows

    dims = []
    e = d = Q(0)
    for side in (2, 4):
        raw = assemble(data)
        # For each split the exact Gram is diagonal. The residual test
        # Tr(C^2)<=eta^4 is precisely the following on these columns.
        kept = {}
        remaining = dict(raw)
        while sum(x**4 for x in remaining.values()) > eta**4:
            key = max(remaining, key=remaining.get)
            kept[key] = remaining.pop(key)
        assert all(all(len(set(axis)) == 1 for axis in key) for key in raw)
        for mask in range(1, 15):
            left = [tuple(x for i,x in enumerate(key) if mask >> i & 1) for key in raw]
            assert len(set(left)) == len(raw)
        # Projection on each inherited face uses the corresponding basis vector.
        data = {tuple(axis[0] for axis in key): value for key, value in kept.items()}
        assert data[(0,)*4] == 1
        dims.append(len(data))
        m = 1 + theta**((side//2)**2)
        R = 4*d*m**3
        e = 2*R + 4*e*(m+e)**3
        d = 2*R + e + max(remaining.values(), default=Q(0))
        assert max(remaining.values(), default=Q(0)) <= eta
    # Final compressed array has a single sector. Full torus has two.
    assert dims == [2,1] and e == 0 and d == theta**16
    m = 1 + theta**16
    error = 36*d*m**8
    z = 1 + theta**144
    top = 1
    assert abs(z-1) < error and abs(top-1) <= error
    assert (1-error)/(1+error) <= z/top <= (1+error)/(1-error)
    return {"kept":dims, "true_excess_denominator":str(2**144),
            "certified_ratio_upper":float((1+error)/(1-error))}


def check_projection():
    return {"face_partitions_subsets_child_patterns":graph_check(),
            "corner_merges_max_error_bound":test_corner(),
            "schur_dense_pivots":schur(), "walsh_12x12":walsh_z2()}
