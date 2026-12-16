"""FL 有限核查。只读内置例子，不读历史，不作生产采样。"""
from itertools import product
import math
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def near(a, b, atol=2e-11):
    np.testing.assert_allclose(a, b, atol=atol, rtol=3e-10)


def finite_table():
    # X_0,...,X_6 form a two-state circle. There are observations T_1,...,T_6.
    bits = np.arange(1 << 13)[:, None] >> np.arange(13) & 1
    x = bits[:, :7]
    t = bits[:, 7:]
    prob = np.prod(np.where(x == np.roll(x, 1, axis=1), 0.9, 0.1), axis=1)
    prob *= np.prod(np.where(x[:, 1:] == t, 0.88, 0.12), axis=1)
    prob /= prob.sum()
    a = np.eye(2)[x[:, 0]]

    def project(f, ids):
        ix = bits[:, ids] @ (1 << np.arange(len(ids)))
        mass = np.bincount(ix, prob)
        return np.stack([np.bincount(ix, prob * c) / mass
                         for c in f.T], axis=1)[ix]

    def inner(f, g):
        return (f * g * prob[:, None]).sum()

    def norm(f):
        return inner(f, f)

    outer = [list(range(i, 7)) + list(range(6 + i, 13))
             for i in range(1, 7)]
    y = [project(a, o) for o in outer]
    g = [project(a, [j + 7, 12]) for j in range(5)]
    grades = []
    for j in range(5):
        pg = project(g[j], outer[j + 1])
        plus = project(a, [j + 7] + outer[j + 1])
        e = norm(plus - g[j])
        d, r = g[j] - pg, pg - y[j + 1]
        grades.append((d, y[j] - y[j + 1]))
        near(g[j], y[j + 1] + d + r)
        near(norm(d) + norm(r), norm(g[j] - y[j + 1]))
        assert norm(r) <= e + 1e-12
        assert norm(g[j] - y[j + 1]) <= 2 * (norm(y[j]) - norm(y[j + 1]) + e) + 1e-12
    for i, j in product(range(5), repeat=2):
        if i != j:
            for a1, a2 in product(grades[i], grades[j]):
                near(inner(a1, a2), 0)

    # Joint deletion differs from a sum of single conditional variances.
    f = sum(g) / len(g)
    keep = [8, 10, 11, 12]
    change = norm(f - project(f, keep))
    one = sum(norm(f - project(f, [j for j in range(7, 13) if j != i]))
              for i in [7, 9])
    assert abs(change - one) > 1e-6
    safe = (2 * g[1] + 2 * g[3] + g[4]) / 5
    near(safe, project(safe, keep))
    assert change <= norm(f - safe) + 1e-12

    # Conditional rows may be evaluated on displaced observations, then
    # multiplied by a signed difference on each arm.
    br = np.array([[1., -.75, -.25], [0., 0., 0.], [0., 0., 0.]])
    wr = np.eye(3) - br
    fixed, first, second, alt = [np.zeros_like(a) for _ in range(4)]
    for i, j in product(range(3), repeat=2):
        ix = 2 * t[:, i] + t[:, j + 3]
        row = project(a, [7 + i, 10 + j])[np.unique(ix, return_index=True)[1]]
        fixed += row[ix]
        for k in range(3):
            first += br[i, k] * row[2*t[:, k] + t[:, j+3]]
            for l in range(3):
                r = row[2*t[:, k] + t[:, l+3]]
                second += wr[i, k] * br[j, l] * r
                alt += wr[i, k] * wr[j, l] * r
    near(fixed - alt, first + second)
    near(alt, project(alt, [8, 9, 11, 12]))
    print(f"FL5/13  {len(bits)} 原子，联合撤两项 {change:.8f}，单项和 {one:.8f}")

    # Local reference rows are compatible with their own observed collars.
    # The two target positions remain jointly distributed given the rest.
    def row_mass(ids, weight=prob):
        key = bits[:, ids] @ (1 << np.arange(len(ids)))
        return np.bincount(key, weight)[key]
    observed = list(range(7, 13))
    full = row_mass(observed)
    q = np.ones(len(a))
    local_information = 0.
    for i, collar in [(7, [8, 12]), (9, [8, 10])]:
        qi = row_mass(collar+[i])/row_mass(collar)
        q *= qi
        cond_i = full/row_mass([j for j in observed if j != i])
        local_information += prob @ np.log(cond_i/qi)
    d = prob @ np.log(full/row_mass(keep)/q)
    assert 0 < d < local_information
    amp = np.column_stack((f, 1-np.linalg.norm(f, axis=1)))
    amp /= np.linalg.norm(amp, axis=1, keepdims=True)
    w = (1-1/12)*amp**2 + 1/36
    q_w = project(w, keep)
    info = np.sum(prob[:, None] * w * np.log(w/q_w))
    total = 0.
    for col in w.T:
        wt = prob * col
        total += wt @ np.log(row_mass(observed, wt)/row_mass(keep, wt)/q)
    near(total, d+info)
    assert info <= 8*max(9, 4*np.log(36))*change
    print(f"FL30  局部替代总差 {d:.8f}，联合传号增量 {info:.8f}")
    e = t[:, ::2] @ np.array([1, 2, 4])
    o = t[:, 1::2] @ np.array([1, 2, 4])
    p = np.bincount(e*8+o, prob).reshape(8, 8)
    c = p / np.sqrt(p.sum(axis=0) * p.sum(axis=1)[:, None])
    ue = np.eye(8)[e]*np.sqrt(prob/p.sum(axis=1)[e])[:, None]
    uo = np.eye(8)[o]*np.sqrt(prob/p.sum(axis=0)[o])[:, None]
    near(ue.T @ uo, c)
    near(ue.T @ (uo @ (uo.T @ ue)), c @ c.T)
    sv = np.linalg.svd(c, compute_uv=False)
    near(sv[0], 1.)
    # The nonzero spectrum of P_even+P_odd is that of this small Gram matrix.
    gram = np.block([[np.eye(8), c], [c.T, np.eye(8)]])
    slow = 2 - np.linalg.eigvalsh(gram)
    for cutoff in [.05, .3, .7, .95]:
        assert np.sum(slow <= cutoff/4) <= np.sum(sv**2 >= 1-cutoff)
    print("FL32  两色归一矩阵与投影乘积，4 个窗口")


def bessel():
    # Three independent local coins choose three of six reports.
    bits = np.array(list(product(range(2), repeat=6)))
    prob = (1 + (np.arange(len(bits)) * 19) % 23).astype(float)
    prob /= prob.sum()
    a = np.eye(4)[(np.arange(len(bits)) * 5 // 9) % 4]

    def proj(f, ids):
        key = bits[:, ids] @ (1 << np.arange(len(ids)))
        return np.stack([np.bincount(key, p * prob) / np.bincount(key, prob)
                         for p in f.T], axis=1)[key]

    def norm(f):
        return ((f * f).sum(axis=-1) * prob).sum()

    coins = np.array(list(product(range(2), repeat=3)))
    rows = np.array([proj(a, [2*j + b for j, b in enumerate(c)]) for c in coins])
    g = rows.mean(axis=0)
    lhs = rhs = 0.
    for i in range(3):
        first_order = np.mean([norm(rows[coins[:, i] == b].mean(axis=0) - g)
                               for b in range(2)])
        rhs += first_order
        for b in range(2):
            keep = [k for k in range(6) if k != 2*i + b]
            ok = rows[coins[:, i] == 1-b].mean(axis=0)
            near(proj(ok, keep), ok)
            charge = norm(g - proj(g, keep))
            assert charge <= first_order + 1e-12
            lhs += charge
    assert lhs <= 2 * rhs + 1e-12
    assert rhs <= norm(rows - g) / len(rows) + 1e-12
    print(f"FL6  八种路线，单项和 {lhs:.8f}，一阶投影和 {rhs:.8f}")


def stencils():
    # Keep 100 uniform factors. This still gives an exact plateau in angle.
    a = 0.5
    n = np.arange(8193, dtype=float)
    k = a / np.pi * np.sinc(a * n / np.pi)
    for j in range(1, 101):
        k *= np.sinc(a * n / (4 * np.pi * j * j))
    sup = a / np.pi + 8 / (36 * np.pi * a) * np.pi**2 / 6
    assert sup < .5
    n0 = 4096
    grid = np.arange(-n0, n0 + 1)
    checks = 0
    for step in [6, 7, 11, 24]:
        b = np.arange(-5, 6) * step
        b += np.sign(b) * (np.abs(b) // (3*step))
        sub = k[np.abs(np.subtract.outer(b, b))]
        assert np.linalg.norm(sub, np.inf) <= sup
        rows = -k[np.abs(np.subtract.outer(b, grid))]
        rows[np.arange(len(b)), n0 + b] += 1
        full = np.linalg.solve(np.eye(len(b)) - sub, rows)
        for pos, i in enumerate(b):
            beta = full[pos].copy()
            beta[np.abs(grid-i) > n0-200] = 0
            beta[n0+i+1] -= beta.sum()
            near(beta[n0+b], np.eye(len(b))[pos])
            near(beta.sum(), 0.)
            for omega in [.01, .06, .15, .24]:
                near(beta @ np.exp(1j*omega*grid), 0., atol=2e-10)
            # Moments expressed in the normalized displacement variable.
            for q in range(1, 9):
                near(beta @ ((grid-i)/n0)**q, 0., atol=2e-10)
            assert np.abs(beta).sum() < 6
            checks += 1
        middle = full[len(b)//2].copy()
    print(f"FL12  {checks} 行，禁集绝对行和证明上限 {sup:.6f}")
    a = .5*np.pi
    alt = -2*a / np.pi * np.sinc(a*grid/np.pi)
    for j in range(1, 101):
        alt *= np.sinc(a*grid/(4*np.pi*j*j))
    alt[n0] = 1
    near(alt[::2], (grid[::2] == 0).astype(float))
    for omega in [0., .02, .15, .6, .8]:
        near(alt @ np.exp(1j*omega*grid), 0.)
    for width in range(1, 17):
        for base in range(width):
            x = base + width*np.arange(32)
            for phase in range(2*width):
                banned = ((x-phase+.5)//width) % 2
                assert np.all(banned[1:] != banned[:-1])
    print("FL31  奇偶差分消矩，16 种层宽")
    return grid, middle


def transfer(grid, beta):
    # Nonuniform symmetric continuous-time Markov kernels as a finite test.
    rates = np.array([[0., .02, .04, .03], [.02, 0., .25, .04],
                      [.04, .25, 0., .3], [.03, .04, .3, 0.]])
    lam, u = np.linalg.eigh(np.diag(rates.sum(axis=1)) - rates)
    lam[0] = 0

    def ker(t, q=0):
        return (u * (np.exp(-t * lam) * (-lam)**q)) @ u.T

    z = np.trace(ker(16))
    report = np.array([[.9, .1, 0], [.1, .899999999999, 1e-12],
                       [.6, .4, 0], [.2, .8, 0]])
    label = np.eye(3)[(np.arange(4)[:, None] + 2*np.arange(4)) % 3]

    def joint(x, y, q=0):
        val = 0.
        for r in range(q + 1):
            val += (-1)**r * math.comb(q, r) * np.einsum(
                "ij,jk,kl,li,ka,lb,ijc->abc", ker(4), ker(x-2, q-r),
                ker(16-x-y, r), ker(y-2), report, report, label)
        return val / z

    def rows(x, y):
        v = joint(x, y)
        return v / v.sum(axis=-1, keepdims=True)

    # For the moving kernel, dominate each absolute second or third
    # derivative by a positive rank-one kernel before integrating.
    for t in [0.5, 1., 4.]:
        for q in (2, 3):
            diag = np.sqrt((u*u) @ (np.exp(-t*lam) * lam**q))
            assert (np.abs(ker(t, q)) <= np.outer(diag, diag) + 5e-15).all()
            near(diag @ diag, np.linalg.svd(ker(t, q), compute_uv=False).sum())

    worst, rare = 0., 1.
    for x, y in [(3.1, 3.4), (3.4, 3.6), (3.79, 3.27)]:
        b = joint(x, y)
        p = b.sum(axis=2)
        near(p.sum(), 1.)
        rare = min(rare, p.min())
        h = .008
        ll, lo, hi, hh = [joint(x + j*h, y) for j in (-2, -1, 1, 2)]
        d1 = (ll - 8*lo + 8*hi - hh) / (12*h)
        d2 = (16*(hi+lo) - (ll+hh) - 30*b) / (12*h**2)
        near(d1, joint(x, y, 1))
        near(d2, joint(x, y, 2), atol=5e-11)
        for l in range(4, 16):
            d = 2.**(-l)
            s = d**(1/3)
            bp = joint(x+d, y)
            bs = joint(x+s, y)
            ps = bs.sum(axis=2)
            err = bp - b - d/s * (bs-b)
            e1 = np.linalg.norm(err, axis=-1) + np.abs(err.sum(axis=2))
            e2 = np.abs(ps + joint(x-s, y).sum(axis=2) - 2*p)
            diff = np.linalg.norm(rows(x+d, y) - rows(x, y), axis=-1)
            assert np.all(p*diff <= 2*d/s*(p+ps) + e1 + 1e-15)
            assert np.all(ps <= 2*p + e2 + 1e-15)
            assert e1.sum() < d*s and e2.sum() < s*s
            two = np.linalg.norm(rows(x+d, y-d) - rows(x, y), axis=-1)
            worst = max(worst, np.sum(p*two**2)/d**(4/3))
    assert rare < 1e-23 and worst < 1

    # Two moving insertions and one fixed insertion on the same circle.
    s, t = 6., 8.
    f = np.diag([.23, .11, .96, .42])
    g = np.diag([.9, .13, .56, .72])
    m = np.diag([.8, .6, .75, .17])
    coeff = (u.T @ f @ u) * (u.T @ g @ ker(16-t) @ m @ u).T / z
    base = coeff * np.exp(-s*lam[:, None] - (t-s)*lam)
    freq = lam - lam[:, None]
    for q in range(13):
        direct = sum((-1)**l * math.comb(q, l) * np.trace(
            ker(s, q-l) @ f @ ker(t-s, l) @ g @ ker(16-t) @ m)
                     for l in range(q+1)) / z
        near(direct, np.sum(base * freq**q))
    lagged = np.exp((grid / 16384.)[:, None] * freq.ravel()) @ base.ravel()
    assert np.ptp(lagged) > 1e-6
    near(beta @ lagged, 0., atol=1e-10)
    print(f"FL8–10  最小行概率 {rare:.2g}，双移距最大归一误差 {worst:.4g}，0 至 12 阶")


def row_change():
    # Separate rows made of nonnegative polynomials. Each component
    # has a known exact second-derivative supremum on [-1, 1].
    rng = np.random.default_rng(158)
    a, c = 10.**(-rng.uniform(0., 24., (2, 1024, 6)))
    m = rng.uniform(-1., 1., (1024, 6)) * 10.**(-rng.uniform(0., 7., (1024, 6)))
    b = a + c*m*m
    e = 2*c
    p = b.sum(axis=-1)
    off = p - b.max(axis=-1)
    worst = 0.
    for q in range(2, 21):
        step = .5**q
        bp = a + c*(m+step)**2
        pp = bp.sum(axis=-1)
        assert (np.abs(bp-b) <= 2*step*(b + np.sqrt(b*e) + step*e)).all()
        change = np.abs(b/p[:, None] - bp/pp[:, None]).sum(axis=-1)
        ratio = (p+pp)*change**2 / (step**2*(off + e.sum(axis=-1)))
        worst = max(worst, ratio.max())
    assert worst < 20
    print(f"FL17–20  19456 次换行，二阶归一最大比 {worst:.4f}")


def variable_scales():
    # Values in units of the base stride. Only the forbidden submatrix
    # is needed for the Neumann test.
    scales = [1, 2, 3, 1, 2]
    centers = [0, 1400, 3400, 5600, 7100]
    blocks = [np.arange(c-5*s, c+5*s+1) for c, s in zip(centers, scales)]
    b = np.concatenate(blocks)
    scale = np.repeat(scales, [len(z) for z in blocks])
    for i, j in product(range(5), repeat=2):
        if i < j:
            assert blocks[j][0] - blocks[i][-1] >= 600*max(scales[i], scales[j])
    shift = np.abs(np.subtract.outer(b, b))
    sigma = 6*scale[:, None]
    freq = shift * (0.5/sigma)
    k = np.sinc(freq/np.pi) * (.5/np.pi) / sigma
    for l in range(1, 61):
        k *= np.sinc(freq/(4*l*l*np.pi))
    # Force the last cluster to use coarse legal replacements.
    k[-len(blocks[-1]):] = 0
    weighted = np.abs(k) * scale / scale[:, None]
    col = 2048*36/(np.pi*599**2)
    assert col < .066 and 1/np.pi + col < .5
    assert max(weighted.sum(axis=0).max(), weighted.sum(axis=1).max()) < .5
    taper = 4096
    assert np.max(np.sum(np.abs(k)*(1+shift/(taper*scale[:, None]))**4, axis=1)) < .5
    start = ((b > 0) & (b < 7101)).astype(float)
    v = start.copy()
    total = np.zeros_like(v)
    major = np.zeros_like(v)
    for _ in range(28):
        total += v
        v = k.T @ v
        major = start + np.abs(k).T @ major
    near(total - k.T @ total, start - v)
    assert np.linalg.norm(v, 1) <= np.linalg.norm(start, 1) * 2**(-28)
    assert (np.abs(total) <= major + 1e-12).all()
    assert np.linalg.norm(scale*major) <= 2*np.linalg.norm(scale*start)
    # The safe complement can be amalgamated into a single state to
    # verify the row algebra.
    safe = 1-k.sum(axis=1)
    g = np.cos(.01*b)
    left = start @ g
    right = total @ (g - k @ g - safe*.7) + (total @ safe)*.7 + v @ g
    near(left, right)

    # Row-normalized kernels in the proof of FL26 act on arbitrary columns.
    grid = np.arange(-200, 7401)
    t = (1+np.abs(grid-b[:, None])/scale[:, None])**(-4) / scale[:, None]
    adj = t.T @ (major*scale)
    assert np.linalg.norm(adj) <= 3*np.linalg.norm(major*scale)
    for j in range(len(b)):
        z = (1 + shift[:, j]/(taper*scale[j]))**(-4)
        small = scale <= scale[j]
        large = ~small
        guest = (major[large]/scale[large] *
                 (1+shift[large, j]/(taper*scale[large]))**(-4)).sum()
        assert z[small] @ major[small] <= 5*taper*scale[j]*(1+guest)
    print(f"FL23–28  {len(b)} 个变宽禁点，列和异区间余量上界 {col:.6f}")


def masks():
    total = 0
    for d in range(1, 10):
        for r in range(d, 5*d + 1):
            h = math.ceil(12*r/d)*d
            assert 12*r <= h <= 13*r
            for l in [d, (r+d)//2, r]:
                lift = math.floor(8*l/d)*d
                assert 7*l <= lift <= 8*l
                assert 4*l + .1*d < lift
                assert 2*r + lift + .1*d < h
                assert 100*r - (2*r + lift + .1*d) > 6*h
                total += 1
    print(f"FL2/11  {total} 组整步、跳距和禁区间隔")


if __name__ == "__main__":
    finite_table()
    bessel()
    masks()
    transfer(*stencils())
    row_change()
    variable_scales()
