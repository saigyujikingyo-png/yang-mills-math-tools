"""Two-copy sign cancellation across successive Wilson time blocks."""
import json
from pathlib import Path

import numpy as np
from scipy.special import ive

from scalar.mixed_odd_replica import arm, z2_wilson


def norm(arms, rest):
    return sum(np.sum((rest@item)**2) for item in arms)


def three_state_check():
    # Check the entire elementary law without approximating a conditional sign.
    for p in (0., 0.01, 0.3, 0.5, 1.):
        for c in (0.001, 0.2, 1.):
            plus, minus = c*p*p, c*(1-p)**2
            d = c*(2*p-1)
            np.testing.assert_allclose([plus-minus,plus+minus], [d,(c+d*d/c)/2])
    g = 0.003
    live = 1.
    for j in range(1, 16):
        live = (live+g*g/live)/2
        np.testing.assert_allclose(live, g/np.tanh(2**j*np.arctanh(g)), rtol=1e-14)
    np.testing.assert_allclose(live, g)


def time_circle(t, shifts, half):
    powers = [np.linalg.matrix_power(t,i) for i in range(half+1)]
    base, signed = zip(*(arm(t, shifts, r) for r in range(3)))
    # Keep even the analytically null branch r=0 to test ordinary cancellation.
    live = list(base)
    denominator = norm(base, powers[half-1])
    history = []
    for b in range(2, half+1):
        parent = [t@s for s in live]
        new_signed = [arm(powers[b],shifts,r)[1] for r in range(3)]
        for d, previous in zip(new_signed,signed):
            np.testing.assert_allclose(d, t@previous, atol=3e-15)
        conflicts = [(1-(d/c)**2)/2 for d,c in zip(new_signed,parent)]
        live = [c*(1-p) for c,p in zip(parent,conflicts)]
        rest = powers[half-b]
        before, after = norm(parent, rest), norm(live, rest)
        true = norm([np.abs(d) for d in new_signed], rest)
        mean_conflict = sum(np.sum((rest@c)*(rest@(c*p))) for c,p in zip(parent,conflicts))/before
        pair_conflict = norm([c*p for c,p in zip(parent,conflicts)], rest)/before
        one_end = sum(np.sum((rest@c)*(rest@(d*d/c))) for c,d in zip(parent,new_signed))
        two_ends = norm(new_signed,rest)
        mirror_square = 2*(one_end-two_ends)/before
        assert mirror_square >= -1e-14
        np.testing.assert_allclose(mean_conflict,(1-two_ends/before)/2-mirror_square/4)
        np.testing.assert_allclose(after/before, 1-2*mean_conflict+pair_conflict)
        assert after >= true-2e-13*denominator
        assert 1.5*mean_conflict-1e-13 <= 1-after/before <= 2*mean_conflict-mean_conflict**2+1e-13
        history.append(dict(b=b, active_over_W=after/denominator, H_over_W=true/denominator,
                            mean_conflict=mean_conflict, envelope_ratio=after/before,
                            mean_squared_mirror_bias_difference=max(0.,mirror_square)))
        signed = new_signed
    np.testing.assert_allclose(np.prod([h["envelope_ratio"] for h in history]), history[-1]["active_over_W"])
    return history


def su2_electric(beta, modes=80, rounds=180):
    """The gauge-invariant class functions of a four-link pure electric loop."""
    j = np.arange(1,modes+1)
    theta = np.pi*j/(modes+1)
    points = np.cos(theta)
    weights = 2*np.sin(theta)**2/(modes+1)
    characters = np.sin(theta[:,None]*j)/np.sin(theta)[:,None]
    eigenvalues = (ive(j,beta)/ive(1,beta))**4
    kernel = (characters*eigenvalues)@(characters.T*weights)
    rho = eigenvalues[1]
    np.testing.assert_allclose(kernel@points,rho*points,atol=6e-14)
    np.testing.assert_allclose(kernel.sum(axis=1),1,atol=7e-14)
    live, signed = np.ones_like(points), points
    ratios = []
    for step in range(rounds):
        prev = np.sqrt(weights@(live**2))
        ordinary = kernel@live
        signed = signed*rho
        live = (ordinary+signed*(signed/ordinary))/2
        ratios.append(np.sqrt(weights@(live**2))/prev)
    predicted = max(rho,0.5)
    np.testing.assert_allclose(ratios[-1],predicted,atol=4e-9,rtol=4e-9)
    return dict(beta=beta, rho=rho, predicted=predicted, ratio_at_180=ratios[-1])


def electric_orbit_bound(side,beta):
    # Haar-normalized unshifted electric kernel, without the common e^(-beta E).
    vol, lines = side**3, side**2
    def log_sphere(z):
        return z+np.log(2*ive(1,z)/z)
    s = 3*vol*beta/(vol-1)
    upper = (vol-1)*log_sphere(s)
    lam = ive(2,beta)/ive(1,beta)
    lower = max(0.,(vol-lines)*log_sphere(beta)-beta*lines*lam**(side-1))
    return dict(side=side,beta=beta, log_electric_upper=upper,
                log_electric_lower=lower,log10_orbit_ratio_lower=(lower-upper)/np.log(10))


if __name__ == "__main__":
    three_state_check()
    t, shifts, _ = z2_wilson()
    t = np.asarray(t, dtype=float)
    t /= np.linalg.eigvalsh(t)[-1]
    result = {2*h:time_circle(t,shifts,h) for h in (2,3,4,5)}
    for n,v in result.items():
        final = v[-1]
        print(n, f'envelope={final["active_over_W"]:.8g}, u={final["H_over_W"]:.8g}',
              [round(q["mean_conflict"],5) for q in v])
    rotor = [su2_electric(beta) for beta in (2.510363,8.,32.)]
    orbit = [electric_orbit_bound(l,beta) for l,beta in ((2,2.299188),(5,2.299188),(6,2.510363))]
    print("SU2 spectra:", [(r["rho"],r["ratio_at_180"]) for r in rotor])
    print("orbit log10 ratios:", [x["log10_orbit_ratio_lower"] for x in orbit])
    out = dict(z2_circles=result,su2_loops=rotor,finite_wilson_uniform_bounds=orbit)
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
