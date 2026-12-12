"""Magnetic and electric slice with two parallel edges, including the temporal bridge."""
from itertools import product
from math import factorial
import numpy as np


def model(q, beta):
    # Two spatial sites. Both links run from the first to the second.
    labels = np.array(list(product(range(q), repeat=2)))
    links = np.exp(2j*np.pi*labels/q)
    mag = np.exp(beta*((links[:, 0]*links[:, 1].conj()).real-1.)/2.)
    elec = np.exp(beta*((links @ links.T.conj()).real-2.))
    transfer = (mag[:,None] * elec * mag[None,:]) / q**2
    transforms = [(i + np.arange(q)) % q for i in range(q)]
    perm = [j[labels[:, 0]]*q + j[labels[:, 1]] for j in transforms]
    ps = np.eye(q*q)[np.array(perm)]
    return links, transfer, ps


def info(T, n, left, right):
    """Direct mutual information between a closed interval and its two endpoints across gaps."""
    k = np.linalg.matrix_power
    z = np.trace(k(T,n))
    a,b,c,d=left,right,1,n-left-right-1
    # Marginals p(x,x') and p(y,z); the log density ratio uses only four pair terms.
    def twolog(w):
        mass = k(T,w)*k(T,n-w).T/z
        assert abs(mass.sum()-1)<1.e-11
        return (mass*np.log(k(T,w))).sum()
    return np.log(z)+twolog(a)+twolog(b)-twolog(n-c)-twolog(n-d)


def test(q, beta, n):
    links, B, unitaries = model(q, beta)
    T0 = unitaries.mean(axis=0) @ B
    v0 = np.linalg.eigvalsh(T0)[-1]
    B, T = B/v0, T0/v0
    # The inserted temporal links carry the full endpoint difference character.
    angle = 2*np.pi*np.arange(q)/q
    charged = np.mean(np.exp(1j*angle[:,None,None])*unitaries,axis=0) @ B
    path = links[:,0]
    value = (.37*links[:,0]+.63*links[:,1]).real
    diff = value[:,None]-value[None,:]
    k = np.linalg.matrix_power
    z = np.trace(k(T,n))
    checks = 0
    errors = []
    missed = []
    vals = []
    for w in range(n):
        complement = k(T,n-w)
        full = k(B,w) * complement.T/z
        obs = (path.conj()[:,None]*path[None,:]*full).sum()
        if w:
            current = (k(charged,w)*complement.T).sum().real/z
            # Unsmeared transporter attached to the same two marked spatial links.
            ch = k(charged,w)*complement.T/z
            value_a = (path.conj()[:,None]*path[None,:]*ch).sum()
            value_b = (path[:,None]*path.conj()[None,:]*ch).sum()
            assert abs(value_a) < 1.e-9 and abs(current)<1.e-10
            errors.append(abs(obs-value_b))
        vals.append(obs.real)
        assert obs.real > 0 and abs(obs.imag)<1.e-10
        for p in (1,2):
            order = 2*p
            truth = (diff**order * full).sum()
            for bound in (0, order):
                phase = np.ones_like(angle)+sum(2*np.cos(j*angle) for j in range(1,bound+1))
                P = np.mean(phase[:,None,None]*unitaries,axis=0)
                errors.append(np.max(abs(P @ P - P)))
                h = [P @ (B*diff**i/factorial(i)) @ P for i in range(order+1)]
                coef = [np.eye(T.shape[0])]+[np.zeros_like(T)]*order
                for step in range(w):
                    coef = [sum(h[i] @ coef[j-i] for i in range(j+1)) for j in range(order+1)]
                compressed = factorial(order)*np.trace(coef[-1] @ complement)/z
                if bound:
                    errors.append(abs(compressed-truth))
                else:
                    missed.append(abs(compressed-truth))
                checks += 1
    vals = np.array(vals)
    assert np.min(vals[:-2]*vals[2:]-vals[1:-1]**2)>-1.e-10
    for b in range(1,n//2+1):
        def weighted_log(j):
            return ((k(T,j)*k(T,n-j).T/z)*np.log(k(T,j))).sum()
        mi = np.log(z)+2*weighted_log(b)-weighted_log(2*b)-weighted_log(n)
        assert -1.e-10 <= mi <= 2*np.log(np.trace(k(T,b)))-np.log(z)+1.e-10
        if 2*b+1<n:
            joint = info(T,n,b,b+1)
            assert -1.e-10 <= joint <= np.log(np.trace(k(T,b))*np.trace(k(T,b+1))/z)+1.e-10
    return checks, max(errors), max(missed)


def check():
    r = [test(11,beta,n) for beta, n in product((.25,1.0,2.3), (4,5,8))]
    assert max(x[1] for x in r) < 1.e-9
    assert min(x[2] for x in r) > .001
    return sum(x[0] for x in r), float(max(x[1] for x in r)), float(min(x[2] for x in r))


if __name__ == '__main__':
    print('sector products, max error, minimum detected failure of premature projection', check())
