"""Two-box diagnostic on the frozen 3-field archive. No fitted response and no CI."""
from pathlib import Path
import hashlib
import math
import numpy as np

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "gradient-probe" / "pilot-parity.npz"
TRI = np.triu_indices(3)


def symmetric(row):
    g = np.zeros((3, 3))
    g[TRI] = row
    return g + np.triu(g, 1).T


def gain(m, x):
    """Schur elimination on 2m-1 time slices with unit diagonal."""
    if m == 1:
        return 1.
    a = 1.
    for _ in range(m-2):
        a = 1. - x*x/(4*a)
    return 1./(1. - x*x/(2*a))


def C(d):
    t = d/(math.hypot(d, 1) + 1.)
    return t**d*(1.-t)/(1.+t)


def boundary(d, eta=.25):
    lo, hi = 0., 1.
    assert C(d) < eta <= 4*d*C(d)
    for _ in range(55):
        x = (lo+hi)/2
        if C(d)*gain(4*d, x) < eta:
            lo = x
        else:
            hi = x
    return hi


def diagnostic(fields, parity):
    _, _, G, _, H, dG, dH = map(symmetric, fields)
    if parity:
        G, H = G-dG, H-dH
    T = np.linalg.inv(np.linalg.cholesky(G))
    xs = np.linalg.eigvalsh(-2*T@H@T.T)
    x = max(abs(xs))
    assert 0 <= x < 1
    J = np.kron(np.eye(7), G) + np.kron(np.eye(7,k=-1) + np.eye(7,k=1), H)
    z = np.linalg.inv(J)[9:12,9:12]
    R = np.linalg.cholesky(G)
    direct = np.linalg.eigvalsh(R.T@z@R)[-1]
    assert abs(gain(4,x) - direct) < 1.e-10
    return x, gain(4,x), C(1)*gain(4,x)


def run():
    with np.load(PILOT, allow_pickle=False) as data:
        y = data["frames"]
        assert str(data["source"])=="f76e2ce5c6e9190b7c727bb9892cac246dce639f23fb1377c6dd3fe035481119"
    assert y.shape == (2,12,48,42) and np.isfinite(y).all()
    assert hashlib.sha256(y[:,:,:,:12].tobytes()).hexdigest()=="212e91357e24dc9da8ba72753c54e917836d443a7406c3bd0d513621ac9ba591"
    for d in (1,2,4,8,16,64,256):
        print("threshold d x d^2(1-x)", d, boundary(d), d*d*(1-boundary(d)))
    for L, frames in zip((4,6),y):
        by = frames.mean(axis=1).reshape(12,7,6)
        for parity in (False,True):
            z = diagnostic(by.mean(axis=0), parity)
            leave = np.array([diagnostic(np.delete(by,i,axis=0).mean(axis=0), parity)
                              for i in range(12)])
            print("box, one-parity, x, gain4, plugin, LOO range", L, parity,
                  *z, leave[:,2].min(), leave[:,2].max())
            assert leave[:,2].max() < .25 and z[2] < .25


if __name__ == "__main__":
    run()
