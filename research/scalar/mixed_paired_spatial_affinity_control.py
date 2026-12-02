"""Check the spatial affinity telescope at finite dimension and in a continuum Gaussian example."""
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
if __package__:
    from .mixed_paired_reflected_path import Interval, fraction_enclosure, pi_interval
else:
    from mixed_paired_reflected_path import Interval, fraction_enclosure, pi_interval


def finite():
    # Three bits sharing a non-product positive transfer matrix.
    rng = np.random.default_rng(56992137)
    b = rng.uniform(.1, 1., (8, 4))
    transfer = b @ b.T + 8*np.eye(8)
    k = np.linalg.matrix_power(transfer, 3)
    joint = k*k/np.trace(k@k)
    rho = joint.sum(axis=1)
    kernels = joint/rho[:, None]
    affinity = np.sqrt(kernels) @ np.sqrt(kernels).T
    thermal = np.trace(np.linalg.matrix_power(k, 4))/np.trace(k@k)**2
    affinity2 = rho @ (affinity**2) @ rho
    losses = np.zeros((3, 3))
    for x, px in enumerate(kernels):
        for z, pz in enumerate(kernels):
            for e in range(3):
                ax = px.reshape(2**e, 2, -1).sum(axis=-1)
                az = pz.reshape(2**e, 2, -1).sum(axis=-1)
                wx, wz = ax.sum(axis=1), az.sum(axis=1)
                local = .5*((np.sqrt(ax/wx[:, None])-np.sqrt(az/wz[:, None]))**2).sum(axis=1)
                scale = rho[x]*rho[z]
                losses[0, e] += scale*np.sqrt(wx*wz) @ local
                losses[1, e] += scale*wx @ local
                # Any positive reciprocal tilt is admissible; fourth-root likelihood ratio here.
                losses[2, e] += scale*(wx*(wz/wx)**.25) @ local
    assert abs(thermal-affinity2) < 4e-14
    assert abs(losses[0].sum()-(1-rho@affinity@rho)) < 3e-14
    assert np.all(losses[0] <= losses[2]+1e-14) and np.all(losses[2] <= losses[1]+1e-14)
    return {"purity": float(thermal), "geometric_prefix_losses": losses[0].tolist(),
            "ordinary_prefix_losses": losses[1].tolist(), "tilted_prefix_losses": losses[2].tolist(),
            "ordinary_purity_lower": float(max(0, 1-losses[1].sum())**2)}


def gaussian():
    pi = pi_interval()
    size = 12
    extent = range(-size, size+1)
    counts = Counter(i*i+j*j+k*k for i in extent for j in extent for k in extent)
    cost, log_affinity = Interval(0), Interval(0)
    for n2, count in counts.items():
        r = (-(pi*pi*n2+64).sqrt()).exp()
        mu = 4*r/((1-r)*(1-r))
        mean = 1/(1+mu/2).sqrt()
        cost += 6*count*(1-mean)
        log_affinity += 6*count*mean.ln()
    # For each mode, both 1-mean and -log(mean) are <= mu/4.
    tail = fraction_enclosure(Fraction(1400*13**2, 4*20**13))
    full_cost = Interval(cost.low, (cost+tail).high)
    fac = 1-full_cost
    result = {"sum_ordinary_losses": [str(full_cost.low),str(full_cost.high)],
              "lower_using_ordinary_prefix": str((fac*fac).low),
              "lower_using_geometric_prefix": str((2*(log_affinity-tail)).exp().low)}
    assert Interval(result["lower_using_ordinary_prefix"]).low > Interval(".942305524").high
    return result


def boundary_covariance():
    rows = []
    for m in (6, 12, 24, 48, 96):
        side = 2*m
        mass_a = 8/m
        n = np.arange(m+1)
        momentum_sq = 4*np.sin(np.pi*n/side)**2
        q = mass_a**2 + (momentum_sq[:, None, None]+momentum_sq[None, :, None]+momentum_sq[None, None, :])
        energy = 2*np.arcsinh(np.sqrt(q)/2)
        mult = np.full(m+1, 2., dtype=float)
        mult[[0, -1]] = 1
        degeneracy = mult[:, None, None]*mult[None, :, None]*mult[None, None, :]
        assert degeneracy.sum() == side**3
        r = np.exp(-m*energy)
        real_mu = (degeneracy*4*r/(1-r)**2).sum()
        e0 = energy[0, 0, 0]
        uniform = 2*side**3*np.sinh(e0)/np.sinh(m*e0)
        variance = 1/(side**3*np.sinh(e0)*np.tanh(m*e0/2))
        # Invert the original 1D periodic precision at zero spatial momentum.
        eye = np.eye(m)
        inverse = np.linalg.inv((2+mass_a**2)*eye-np.roll(eye, 1, axis=0)-np.roll(eye, -1, axis=0))
        rho = inverse[m//2, 0]/inverse[0, 0]
        conditional = inverse[0, 0]*(1-rho**2)
        assert abs(uniform - .5*side**3*rho**2/conditional) < 3e-9
        assert abs(uniform*variance - 4*r[0, 0, 0]/(1-r[0, 0, 0])**2) < 1e-13
        rows.append({"m": m, "true_boundary_averaged_KL": float(real_mu),
                     "two_fixed_uniform_boundaries_KL": float(uniform),
                     "true_zero_mode_spatial_average_difference_variance": float(variance)})
    return rows


def plot_boundary(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    m = [r["m"] for r in rows]
    fig, ax = plt.subplots(figsize=(6.3, 3.9), layout="constrained")
    ax.plot(m, [r["two_fixed_uniform_boundaries_KL"] for r in rows], "o-", color="#a94d29",
            label="Two fixed slices separated by one field unit")
    ax.plot(m, [r["true_boundary_averaged_KL"] for r in rows], "s-", color="#206589",
            label="Average over two equilibrium slices")
    ax.set(xscale="log", yscale="log", xlabel="Time steps at fixed physical period", ylabel="Conditional KL (nats)",
           title="Four-dimensional free scalar field, mass × period = 8")
    ax.set_xticks(m, [str(i) for i in m])
    ax.minorticks_off()
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y", alpha=.22)
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(Path(__file__).with_name("mixed_paired_spatial_boundary_covariance.png"), dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    rows = boundary_covariance()
    report = {"finite": finite(), "six_full_continuum_real_gaussian_fields_x8": gaussian(),
              "single_field_boundary_covariance": rows}
    plot_boundary(rows)
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))
