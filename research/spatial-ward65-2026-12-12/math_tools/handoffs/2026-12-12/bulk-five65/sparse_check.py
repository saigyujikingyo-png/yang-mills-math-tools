"""Exact positive decomposition on discrete traces with overlapping coordinates."""
import itertools
import numpy as np


def verify():
    xyz = np.array(list(itertools.product(range(4), repeat=4)))
    r0, r1, b, x = xyz.T
    points = len(xyz)
    prior = np.exp(-.11*r0*r0-.19*r1*r1+.03*b+.021*r0*r1)
    prior *= (1 + .1*(b-1)*(b <= 2))
    # The first two factors read different functions of the same high trace.
    # A third reads every coordinate including the residual wall variable.
    labels = (r0+r1, 3+r0-r1, (r0*4+r1)*16+b*4+x, x)
    domains = (7, 7, 256, 4)
    reports = {}
    maxerr, failed = 0., 0.
    for z in (-.7, .6, .92):
        logs = (.06*z*np.sin((r0+r1)/3), .07*(z-.5)*np.sin((r0-r1)/4),
                .015*np.cos((r0+2*r1+x-b)*(z+1)), (.1*z-.06)*x)
        prefactors = (.06, .09, .015, .5)
        columns = []
        for fi, (log, size, code, budget) in enumerate(zip(logs, domains, labels, prefactors)):
            a = np.exp(log)
            rare = fi != 3
            prev = np.full(points, np.exp(-budget) if rare else 0.)
            col = [((-1, 0), prev.copy(), np.ones(points, dtype=bool))] if rare else []
            levels = int(np.ceil(np.log2(size)))
            for k in range(levels+1):
                cell = code // (2**(levels-k))
                nxt = np.zeros(points)
                for digit in np.unique(cell):
                    mask = cell == digit
                    base = a[mask].min()
                    if not rare:
                        base *= 1-2**(-1-k/2)
                    nxt[mask] = base
                    inc = (base-prev) * mask
                    assert inc.min() > -1e-14
                    if inc.max() > 0.:
                        col.append(((k, digit), inc, mask))
                prev = nxt
            if not rare:
                # Singleton cells permit summing the entire remaining geometric tail exactly.
                for digit in np.unique(code):
                    mask = code == digit
                    col.append(((levels+1, digit), (a-prev)*mask, mask))
            else:
                act = 1 - np.exp(-budget)/a
                assert act.min() > -1e-14 and act.max() <= 2*budget
            assert np.max(abs(np.sum([v for _, v, _ in col], axis=0)-a)) < 1e-14
            columns.append(col)
        # Recurse through joint fields with early pruning of empty intersections.
        total = np.zeros(points)

        def descend(i, keys, mass, region):
            nonlocal maxerr, failed
            if i == len(columns):
                target = prior*region
                assert target.sum() > 0.
                target /= target.sum()
                maxerr = max(maxerr, np.max(abs(mass/mass.sum()-target)))
                reports.setdefault(keys, []).append((z, mass.sum()))
                if keys[0][0] >= 0 and keys[2][0] == -1:
                    failed = max(failed, np.max(abs(target-prior/prior.sum())))
                total[:] += mass
                return
            for key, val, support in columns[i]:
                new = region & support
                if new.any() and val[new].max() > 0.:
                    descend(i+1, keys+(key,), mass*val, new)

        descend(0, (), prior.copy(), np.ones(points, dtype=bool))
        assert np.max(abs(total-prior*np.exp(sum(logs)))) < 1e-12
    shared = sum(len(v) == 3 for v in reports.values())
    assert maxerr < 1e-13 and failed > .01 and shared > 100
    print("positive decomposition, common messages, decoder error, omitted-grid defect",
          shared, maxerr, failed)

    # SU(2) Haar-like independent vertex test in the exact center subgroup.
    values = []
    for sx, sy, sz in itertools.product((-1, 1), repeat=3):
        values.append((sx*sy, sy*sz, sz*sx))
    assert np.mean(np.prod(values, axis=1)) == 1.
    assert np.mean([np.prod(row) for row in itertools.product((-1, 1), repeat=3)]) == 0.


if __name__ == "__main__":
    verify()
