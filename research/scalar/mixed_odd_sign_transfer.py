"""Two-arm absolute amplitudes and sign cancellation on a fixed time circle."""
import argparse
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from .mixed_odd_translation import arm, ising_slice


def spin_transfer():
    transfer, translations = ising_slice()
    vacuum = np.linalg.eigvalsh(transfer)[-1]
    transfer = transfer/vacuum
    proj_x = sum(transfer[:, translations[x, 0]] for x in range(3))/3
    proj_y = sum(transfer[:, translations[0, y]] for y in range(3))/3
    proj_xy = sum(transfer[:, perm] for perm in translations.values())/9
    sector = transfer-proj_x-proj_y+proj_xy
    edge = np.linalg.eigvalsh(sector)[-1]
    print(f"Ising: filtered energy {-math.log(edge):.9f}")
    final = 12
    ordinary = [np.eye(len(transfer)), transfer]
    filtered = [ordinary[0], sector]
    for _ in range(2, final+1):
        ordinary.append(transfer @ ordinary[-1])
        filtered.append(sector @ filtered[-1])
    centers = [arm(ordinary[final], translations, r)[0] for r in range(3)]
    endpoints = [arm(filtered[final], translations, r)[1] for r in range(3)]
    positive = sum(np.sum(s*s) for s in centers)
    numerator = sum(np.sum(d*d) for d in endpoints)
    hs = []
    for b in range(1, final+1):
        total = 0.
        for r in (1, 2):  # r=0 signed arm vanishes identically
            signed = arm(filtered[b], translations, r)[1]
            total += np.sum((ordinary[final-b] @ np.abs(signed))**2)
        hs.append(total)
    normalized = np.array(hs)/positive
    assert np.all(np.diff(normalized)<0) and normalized[0] < 1
    true = numerator/positive
    np.testing.assert_allclose(normalized[-1], true, rtol=2e-12)
    np.testing.assert_allclose(np.prod(normalized[1:]/normalized[:-1])*normalized[0],
                               true, rtol=2e-12)
    # Independent one-block calculation via the two endpoints of the remaining band.
    for b in (1, 4, 8, 11):
        pos_norm = abs_norm = error_num = 0.
        for r in (1, 2):
            signed = arm(filtered[b], translations, r)[1]
            a = transfer @ np.abs(signed)
            d = sector @ signed
            propagated = ordinary[final-b-1]
            amp_pos, amp_abs = propagated @ a, propagated @ np.abs(d)
            pos_norm += np.sum(amp_pos**2)
            abs_norm += np.sum(amp_abs**2)
            error = np.maximum(0., (a-np.abs(d))/2)
            error_num += np.sum((propagated @ error)*amp_pos)
        loss = 1-abs_norm/pos_norm
        np.testing.assert_allclose(loss, 1-normalized[b]/normalized[b-1], rtol=3e-12)
        err = error_num/pos_norm
        assert 2*err-1.e-12 <= loss <= 4*err+1.e-12
        print(f"  cut {b}->{b+1}: one-end error {err:.8f}, two-arm loss {loss:.8f}")
    print(f"  fixed circumference 24, initial H1/W {normalized[0]:.9g}, "
          f"product {true/normalized[0]:.9g}, exact u24 {true:.9g}")
    attenuation = []
    steps = (1, 2, 4, 8, 12, 24, 48)
    for k in steps:
        tk = ordinary[k] if k<=final else np.linalg.matrix_power(transfer, k)
        sk = filtered[k] if k<=final else np.linalg.matrix_power(sector, k)
        signed_norm = absolute_norm = 0.
        for r in (1, 2):
            source = arm(filtered[1], translations, r)[1]
            signed_norm += np.sum((sk @ source)**2)
            absolute_norm += np.sum((tk @ np.abs(source))**2)
        attenuation.append((k, signed_norm/absolute_norm))
    eff = -math.log(attenuation[-1][1]/attenuation[-2][1])/(2*(steps[-1]-steps[-2]))
    print(f"  fixed-source sign correlation at k={steps}: "
          + ", ".join(f"{ratio:.6g}" for _, ratio in attenuation))
    print(f"  sign energy from k={steps[-2]},{steps[-1]}: {eff:.9f}")
    assert abs(eff+math.log(edge)) < 0.005


def absolute_gaussian(rho):
    return (2/math.pi)*(math.sqrt((1-rho)*(1+rho))+rho*math.asin(rho))


def physical_rate(mass, period):
    # The central sign-carrying interval has physical length P.
    energy = math.hypot(mass, math.sqrt(2)*2*math.pi/period)
    rho = math.exp(-energy*period)
    return energy+math.log(absolute_gaussian(rho))/period


def gaussian(figure):
    for rho in (.01, .4, .95):
        # Independent integral of |X| E[|Y| | X] over the normal marginal.
        sd = math.sqrt(1-rho*rho)
        def integrand(x):
            mean = rho*x
            folded = sd*math.sqrt(2/math.pi)*math.exp(-mean*mean/(2*sd*sd))
            folded += mean*math.erf(mean/(math.sqrt(2)*sd))
            return 2*x*math.exp(-x*x/2)*folded/math.sqrt(2*math.pi)
        assert abs(quad(integrand, 0, np.inf)[0]-absolute_gaussian(rho)) < 1e-12
    for m in (0., .4, 1.):
        rates = [physical_rate(m, p) for p in (12, 48, 192)]
        print(f"  one Gaussian mode m={m}: P=12,48,192 rates "
              + ", ".join(f"{v:.8f}" for v in rates))
    if figure:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7.2, 4.6), layout="constrained")
        period = np.geomspace(8, 384, 180)
        for m, color in ((1., "#065f70"), (.4, "#86531b"), (0., "#653f78")):
            vals = [physical_rate(m, p) for p in period]
            ax.semilogx(period, vals, color=color, lw=2.3, label=f"mass {m:g}")
            ax.axhline(m, color=color, ls=":", lw=1.1)
        ax.set(xlabel="Spatial period P and Euclidean propagation length",
               ylabel="Effective energy from sign correlation",
               title="Sign propagation of a mixed-momentum Gaussian mode",
               ylim=(-.035, 1.55))
        ax.set_xticks([8, 16, 32, 64, 128, 256])
        ax.set_xticklabels(["8", "16", "32", "64", "128", "256"])
        ax.legend(frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.2)
        fig.savefig(figure, dpi=170)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    spin_transfer()
    gaussian(args.figure)
