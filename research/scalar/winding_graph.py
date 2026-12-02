"""Character, finite-resolution and four-dimensional shell checks for Wilson lines."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import asinh, ceil, comb, log, log1p, pi
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ive

from scalar.column_pair import ONE, conjugate, multiply
from scalar.open_gram_figure import style


def character_moments():
    nodes = np.arange(1, 361) * pi / 361
    weights = 2 * np.sin(nodes)**2 / 361
    degrees = np.arange(91)
    characters = np.sin(np.outer(nodes, degrees+1)) / np.sin(nodes[:, None])
    for beta in (0.25, 2.3, 4., 10.):
        staple = 6 * beta
        single_density = np.exp(staple * (np.cos(nodes)-1))
        single_density /= single_density @ weights
        multipliers = ive(degrees+1, staple) / ive(1, staple)
        direct = (weights * single_density) @ characters[:, :9] / (degrees[:9]+1)
        np.testing.assert_allclose(direct, multipliers[:9], atol=2e-14)
        assert multipliers[1] < np.exp(-asinh(1/(4*beta)))
        assert np.all(multipliers <= multipliers[1]**degrees + 2e-14)
        m = ceil(8*beta)
        path_density = characters @ ((degrees+1)*multipliers**m)
        deviation = np.dot((degrees[1:]+1.)**2, multipliers[1:]**m)
        chi_squared = np.dot((degrees[1:]+1.)**2, multipliers[1:]**(2*m))
        np.testing.assert_allclose(weights @ (path_density-1)**2, chi_squared, atol=3e-14)
        np.testing.assert_allclose(weights @ path_density, 1., atol=3e-14)
        assert max(abs(path_density-1)) <= deviation + 2e-13
        x = multipliers[1]**m
        assert 4*x <= deviation + 1e-15 and deviation <= (1+x)/(1-x)**3-1+1e-15
        print(f"beta={beta:g}, integrated edges={m}, worst single-line "
              f"density excess={deviation:.8f}, chi-square={chi_squared:.8f}")


def shift(site, axis):
    return tuple(n + (j == axis) for j, n in enumerate(site))


def face(site, i, j):
    return (((site, i), 1), ((shift(site, i), j), 1),
            ((shift(site, j), i), -1), ((site, j), -1))


def loop(links, path):
    out = ONE
    for edge, sign in path:
        q = links[edge]
        out = multiply(out, q if sign == 1 else conjugate(q))
    return np.asarray(out)


def shell_data(width):
    dimension = 4
    vertices = set(product(range(-width, width+1), repeat=dimension))
    inside = {(x, i) for x in vertices for i in range(dimension)
              if shift(x, i) in vertices}
    pure, mixed = [], defaultdict(list)
    for x in product(range(-width-1, width+1), repeat=dimension):
        for i, j in combinations(range(dimension), 2):
            oriented = face(x, i, j)
            touching = [(edge, s) for edge, s in oriented if edge in inside]
            if not touching:
                continue
            if len(touching) == 4:
                pure.append(oriented)
                continue
            assert len(touching) == 1
            edge, sign = touching[0]
            if sign == -1:
                oriented = tuple((e, -s) for e, s in reversed(oriented))
            k = oriented.index((edge, 1))
            return_path = (oriented[k:]+oriented[:k])[1:]
            mixed[edge].append((face(x, i, j), return_path))
    return inside, pure, mixed


def check_shell(width):
    inside, pure, mixed = shell_data(width)
    side = 2*width+1
    counts = Counter(len(paths) for paths in mixed.values())
    expected = {k: 4*(side-1)*comb(3, k)*2**k*(side-2)**(3-k) for k in (1, 2, 3)}
    assert counts == expected
    all_faces = pure + [original for paths in mixed.values() for original, _ in paths]
    all_edges = sorted({edge for path in all_faces for edge, _ in path})
    shell = set(all_edges)-inside
    for x, i in shell:
        assert max(max(map(abs, x)), max(map(abs, shift(x, i)))) <= width+1
        assert max(max(map(abs, x)), max(map(abs, shift(x, i)))) >= width
    rng = np.random.default_rng(99604 + width)

    def quat():
        q = rng.normal(size=4)
        return q / np.linalg.norm(q)

    links = {e: quat() for e in all_edges}

    def boundary_sums(state):
        return {e: sum((np.array(conjugate(loop(state, p))) for _, p in paths),
                       start=np.zeros(4)) for e, paths in mixed.items()}

    external = boundary_sums(links)
    for _ in range(2):
        for e in sorted(inside):
            links[e] = quat()
        original = sum(loop(links, path)[0] for path in all_faces)
        reduced = sum(loop(links, path)[0] for path in pure)
        reduced += sum(links[e] @ S for e, S in external.items())
        np.testing.assert_allclose(original, reduced, atol=1e-11)
    sites = sorted({v for x, i in all_edges for v in (x, shift(x, i))})
    gauge = {v: quat() for v in sites}
    varied = {(x, i): multiply(multiply(gauge[x], q), conjugate(gauge[shift(x, i)]))
              for (x, i), q in links.items()}
    transformed = boundary_sums(varied)
    for (x, i), S in external.items():
        expected_sum = multiply(multiply(gauge[x], S), conjugate(gauge[shift(x, i)]))
        np.testing.assert_allclose(transformed[x, i], expected_sum, atol=5e-14)
    print(f"4D box with {side} sites per axis: {len(inside)} integrated edges, "
          f"{len(shell)} exterior edges, attachment counts {dict(sorted(counts.items()))}")


def certified_width(power, metric, dimension=4, tolerance=.01):
    """Smallest trial width passing a sufficient analytic bound on a 2**power torus."""
    s = power*log(2)
    size = 2**power
    beta = 1+11/(3*pi**2)*s
    exponent = asinh(1/(4*beta))
    # F(x) <= 32*x for x <= 1/2, then use exp(M*F)-1.
    moment, target = (1, tolerance) if metric == "uniform" else (2, 4*tolerance**2)

    def passes(width):
        log_count = log(dimension)+dimension*log(size//width)
        decay = moment*(width-2)*exponent
        return decay >= max(log(2), log(32)+log_count-log(log1p(target)))

    lo, hi = 2, size
    assert passes(hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    assert not passes(hi-1) and passes(hi)
    return hi


def figure():
    style()
    fig, panels = plt.subplots(1, 2, figsize=(10.6, 3.7), layout="constrained")
    ax, critical = panels
    degrees = np.arange(1, 115)
    steps = np.arange(8, 321)
    for beta, color in ((2., "#176f76"), (4., "#aa6429"), (8., "#714c82")):
        r = ive(degrees+1, 6*beta) / ive(1, 6*beta)
        upper = np.array([(degrees+1.)**2 @ (r**int(m)) for m in steps])
        ax.plot(steps, upper, color=color, lw=2, label=rf"$\beta={beta:g}$")
    ax.set(yscale="log", ylim=(1e-8, 45), xlim=(8, 320),
           xlabel="每条直线上作条件积分的细链接数",
           ylabel="单线密度偏离 Haar 的最大值", title="真实单链接条件核的周长抑制")
    ax.legend(frameon=False)
    powers = np.arange(12, 201, 2)
    slope = 11/(3*pi**2)
    for metric, factor, label, color in (("uniform", 16, "一致密度", "#176f76"),
                                         ("tv", 8, "总变差", "#aa6429")):
        y = [certified_width(int(k), metric)/(k*log(2))**2 for k in powers]
        critical.plot(powers, y, color=color, lw=2, label=label)
        critical.axhline(factor*slope, color=color, alpha=.7, ls="--")
    critical.set(xlabel=r"$\log_2(1/a)$", ylabel=r"足够的边长 $b\,/\,\log^2(1/a)$",
                 title="四维整张粗图的 1% 条件误差界")
    critical.legend(frameon=False)
    for panel in panels:
        panel.grid(axis="y", alpha=.16)
        panel.set_axisbelow(True)
    fig.savefig(Path(__file__).with_name("winding-resolution.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    character_moments()
    for w in (1, 2, 3):
        check_shell(w)
    for n in (12, 32, 96, 200):
        print(f"log2(1/a)={n}, sufficient widths for one percent: "
              f"uniform {certified_width(n, 'uniform')}, TV {certified_width(n, 'tv')}")
    figure()
