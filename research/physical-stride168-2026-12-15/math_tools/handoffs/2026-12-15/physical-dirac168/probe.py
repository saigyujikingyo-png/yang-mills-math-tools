"""Ten loop coordinates and five two-wall predictors. No file writes on import."""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
D = 10
HALF = 5
P = 2 * D + HALF
BETAS = (2.299188, 2.510363)
CHAINS = 16
BURN = 256
THIN = 4
SAMPLES = 128


def read_moments(path):
    rows = np.loadtxt(path, delimiter=',')
    assert np.isfinite(rows).all() and len(rows) == 4*CHAINS
    assert (rows[:, :3] == [[i%4, i//4, SAMPLES] for i in range(4*CHAINS)]).all()
    rows = rows[:, 3:].reshape(CHAINS, 4, -1).transpose(1, 0, 2)
    means = rows[:, :, :P]
    pos = P
    matrices = []
    for n in (P, D, D):
        i, j = np.tril_indices(n)
        b = np.zeros((4, CHAINS, n, n))
        b[:, :, i, j] = b[:, :, j, i] = rows[:, :, pos:pos+len(i)]
        assert np.linalg.eigvalsh(b).min() > 0
        matrices.append(b)
        pos += len(i)
    assert rows.shape[2] == pos
    return tuple((means[k], *(m[k] for m in matrices)) for k in range(4))


def pool(group, selection):
    means, covs, energies, lower = [m[selection] for m in group]
    mu = means.mean(0)
    centered = means - mu
    cov = covs.mean(0) + centered.T @ centered / len(means)
    return mu, cov, energies.mean(0), lower.mean(0)


def eig(a, b):
    t = np.linalg.inv(np.linalg.cholesky(b))
    m = t @ a @ t.T
    assert np.max(abs(m-m.T)) < 1e-8
    vals, vecs = np.linalg.eigh(m)
    return vals, t.T @ vecs


def fit(group, L, selection=slice(0, CHAINS//2)):
    mean, cov, e, lo = pool(group, selection)
    gram = cov[:D, :D]
    wall = cov[D:D+HALF, D:D+HALF]
    wc = cov[D:D+HALF, :D]
    mapper = np.linalg.solve(wall, wc)
    hi = gram - wc.T @ mapper
    val, modes = eig(L**2*e + hi, gram)
    lam = eig(e, gram)[0]
    c = modes[:, 0]
    if c[np.argmax(abs(c))] < 0:
        c = -c
    # g approximates H0^(-1)f in the trial space.
    g = np.linalg.solve(e, gram @ c)
    predictor = mapper @ c
    assert abs(c @ gram @ c-1) < 1e-10
    assert np.linalg.norm((L**2*e + hi) @ c-val[0]*gram @ c) < 1e-8
    return c, g, predictor, mean, val, lam


def evaluate(group, L, model, selection=slice(CHAINS//2, CHAINS)):
    c, g, predictor, mean, val, lam = model
    mu, cov, e, lo = pool(group, selection)
    gram = cov[:D, :D]
    s = c @ gram @ c
    # Center by population identities, estimated with the validation moments.
    # The fitted predictor and its intercept remain fixed from training.
    fc = np.r_[c, -predictor, np.zeros(D)]
    hi = (fc @ cov @ fc + (fc @ (mu-mean))**2) / s
    low = c @ lo @ c / s
    dirichlet = L**2 * (c @ e @ c) / s
    plaq = (mu[0]+mu[HALF]) / (2*np.sqrt(3*L**4))
    u = np.r_[-c, np.zeros(HALF), g]
    err = np.sqrt((u @ cov @ u + (mu[-D:] @ g)**2) / s)
    return np.array([plaq, s, dirichlet, low, hi, dirichlet+low, dirichlet+hi,
                     (c @ cov[:D, -D:] @ c) / (c @ e @ c), err,
                     (mu[:D]-mean[:D]) @ c / np.sqrt(s),
                     (c @ e @ g)/s])


def coef_text(data):
    lines = []
    for box, group in enumerate(data):
        model = fit(group, 6 + 2*(box//2))
        lines.append(' '.join(f'{v:.16g}' for v in np.r_[model[0], model[1]]))
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    data = read_moments(HERE/'moments.csv.gz')
    print(coef_text(data), end='')
