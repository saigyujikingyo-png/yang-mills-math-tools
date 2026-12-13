"""Stationary/open bridge, arbitrary outer insertions and spatial entropy checks.

The small finite examples here diagnose algebra and limiting conventions.
The certificate with continuous SU(2) data is in sector_bridge.py.
"""
from itertools import product
import numpy as np
from scipy.special import xlogy
from scipy.linalg import expm


def spectral_test(rng):
    checks = 0
    strict = 0
    for n in range(2, 10):
        for t in (.08, .37, .75, 1., 2., 4.):
            S = rng.uniform(.01, 1, (n, n))
            S = S+S.T
            S -= np.diag(S.sum(1)-rng.uniform(-.1, .1, n))
            T = expm(t*S/n)
            vals, vec = np.linalg.eigh(T)
            psi = abs(vec[:, -1])
            vals /= vals[-1]
            P = T/np.linalg.eigvalsh(T)[-1]/np.outer(psi, psi)
            pi = psi**2
            assert np.max(abs(P@pi-1)) < 2e-12
            p2 = (P*pi) @ P
            p4 = (p2*pi) @ p2
            q2, q4 = p2-1, p4-1
            M = np.diag(q2).max()
            B = np.diag(q4).max()
            hs = np.sqrt(np.sum(vals[:-1]**4))
            assert abs(np.sqrt(pi@(q2*q2)@pi)-hs) < 1e-11
            bound = (2+M/2)*vals[-2]**2 + (1+M)*hs/2
            if M < 1:
                bound = min(bound, (2+M)*vals[-2]**2/(1-M))
            J = np.einsum('i,j,k,ij,ik->ijk', pi, pi, pi, P, P)
            neg = np.einsum('ijk,jk->i', J, np.maximum(0., -q2))/pi
            assert np.all(neg <= ((1+np.diag(q2))*hs-np.diag(q4))/2+1e-11)
            def ratio(E):
                j = E.reshape(n, -1)/E.sum()
                a = np.sqrt(j.sum(1))
                b = np.sqrt(j.sum(0))
                return np.linalg.svd(j/np.outer(a, b), compute_uv=False)[1]**2
            old = ratio(J)
            assert old <= bound+2e-11
            for i in range(5):
                # Positive insertion, with four empty steps on each side.
                f = rng.gamma(.18, 1, (n, n))
                if i == 0:
                    f = np.diag(np.diag(f))
                weight = p4 @ f @ p4
                new = ratio(J*weight[None])
                assert new <= old*(weight.max()/weight.min())+2e-11
                if B < 1:
                    budget = bound*((1+B)/(1-B))**2
                    assert new <= budget+2e-11
                    strict += int(budget < 1)
                checks += 1
    return checks, strict


def entropy(p):
    return -xlogy(p, p).sum()


def mm(p):
    return entropy(p.sum(0))+entropy(p.sum(1))-entropy(p)


def stationary(rng):
    # Periodic one-dimensional version of (113) with a local stochastic channel.
    # With all physical crossing sites retained, the cost is at most two
    # independent boundary alphabets per block (each a hidden binary state).
    count = 0
    for length in (6, 8, 10, 12):
        X = np.asarray(list(product((0, 1), repeat=length)))
        for rep in range(8):
            g = rng.uniform(.1, 1., (2, 2))
            K = g.T@g + np.eye(2)*rng.uniform(0., 5.)
            w = np.prod(K[X, np.roll(X, -1, axis=1)], axis=1)
            w /= w.sum()
            # Each hidden site produces one independently noisy binary output.
            B = rng.dirichlet([1.2, 1.5], size=2)
            a = w.reshape([2]*length)
            for i in range(length):
                a = np.tensordot(a, B, axes=(0, 0))
            for m in (2, 3, 4):
                if length % m:
                    continue
                p = a.reshape(2**m, -1)
                H = entropy(p.sum(1))
                excess = H*length/m-entropy(p)
                assert -1e-12 <= excess <= mm(p)*(length/m)+2e-12
                assert mm(p) <= 2*np.log(2)+2e-12
                count += 1
    # A shared bit carried by every site shows why counting the three whole
    # spatial strip excesses alone need not control the cube excess.
    n = 5
    assert (n**3-1)*np.log(2) > 3*(n-1)*np.log(2)
    return count


def test():
    rng = np.random.default_rng(960105)
    total, strict = spectral_test(rng)
    print("Bridge", total, "tilts,", strict, "nontrivial estimates, entropy",
          stationary(rng), "partition checks")


if __name__ == "__main__":
    test()

