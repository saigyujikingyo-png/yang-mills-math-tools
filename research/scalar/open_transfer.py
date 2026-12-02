"""Independent finite-state checks of the open-slab doubling and projection formulas."""

import numpy as np
from scipy.linalg import null_space


def covariance_operator(transfer, h, steps):
    block = np.linalg.matrix_power(transfer, steps)
    v = block @ h
    a = h @ v
    return (block - np.outer(v, v) / a) / a, v, a


def direct_joint(transfer, h, steps):
    weights = h[:, None] * np.linalg.matrix_power(transfer, steps) * h
    return weights / weights.sum()


def maximal_correlation(joint):
    scaled = joint / np.sqrt(np.outer(joint.sum(axis=1), joint.sum(axis=0)))
    return np.linalg.svd(scaled, compute_uv=False)[1]


def verify():
    rng = np.random.default_rng(281126)
    size = 17
    noise = rng.uniform(.03, .9, (size, 5))
    transfer = noise @ noise.T + np.diag(rng.uniform(1., 16., size))
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    boundary = np.eye(size)[0]
    h = transfer @ boundary
    h /= np.linalg.norm(h)
    probes = rng.normal(size=(size, 4))
    g = h[:, None] * (probes - h**2 @ probes)
    K0 = g.T @ g
    spacer = np.eye(size) - np.outer(h, h) - g @ np.linalg.solve(K0, g.T)
    lams, states = np.linalg.eigh(transfer)
    overlap = abs(h @ states[:, -1])
    for n in (1, 2, 3, 5):
        G, v, a = covariance_operator(transfer, h, n)
        G2, _, a2 = covariance_operator(transfer, h, 2*n)
        j = a2/a**2
        np.testing.assert_allclose(G2*j, G @ (np.eye(size)-np.outer(v, v)/(v@v)) @ G,
                                   atol=1e-13)
        K, K2 = g.T @ G @ g, g.T @ G2 @ g
        joint = direct_joint(transfer, h, n)
        joint2 = direct_joint(transfer, h, 2*n)
        p = joint.sum(axis=0)
        np.testing.assert_allclose(K, probes.T @ (joint-np.outer(p,p)) @ probes, atol=1e-12)
        change = (joint2.sum(axis=0)-p) @ probes
        loss = j*(K2+np.outer(change, change)) - K @ np.linalg.solve(K0, K)
        np.testing.assert_allclose(loss, (spacer @ G @ g).T @ (spacer @ G @ g), atol=1e-12)
        np.testing.assert_allclose(j, np.sum((p/h)**2), atol=1e-12)
        norm = np.linalg.eigvalsh(G)[-1]
        assert lams[-2]**n <= norm <= lams[-2]**n/overlap**4
        # Scalar norm and higher Krylov moments from three Dirichlet matrix elements.
        x=g[:,0]
        B=np.linalg.matrix_power(transfer,n)/a
        powers=[np.linalg.matrix_power(B,k) for k in range(7)]
        alpha=np.array([h @ op @ h for op in powers])
        beta=np.array([x @ op @ h for op in powers])
        gamma=np.array([x @ op @ x for op in powers])
        squared=np.convolve(beta[1:],beta[1:])
        ratio=[]
        for k in range(5):
            ratio.append((squared[k]-sum(alpha[j+1]*ratio[k-j] for j in range(1,k+1)))/alpha[1])
        from_slabs=gamma[:6]-np.r_[0.,ratio]
        direct=[x @ np.linalg.matrix_power(G,k) @ x for k in range(6)]
        np.testing.assert_allclose(from_slabs,direct,atol=2e-11)
        assert norm>=from_slabs[2]/from_slabs[1]-1e-12
        # Same physical box, half-time measured with the actual probability marginals.
        half = h[:, None]*np.linalg.matrix_power(transfer, n)*v/a2
        np.testing.assert_allclose(maximal_correlation(joint2), maximal_correlation(half)**2,
                                   atol=1e-13)
    basis, _ = np.linalg.qr(rng.normal(size=(size,size)))
    eigenvalues = .77**np.arange(size)
    D = (basis * eigenvalues) @ basis.T
    cut = 2
    M = np.diag(rng.uniform(.25, 1., size))
    A = (M @ basis[:, :cut] * eigenvalues[:cut]) @ (M @ basis[:, :cut]).T
    T = M @ D @ M
    R = T - A
    n = 4
    columns = [np.linalg.matrix_power(T,k) @ M @ basis[:,:cut] for k in range(n)]
    orthogonal = null_space(np.column_stack([h, *columns]).T)
    np.testing.assert_allclose(np.linalg.matrix_power(T,n) @ orthogonal,
                               np.linalg.matrix_power(R,n) @ orthogonal, atol=1e-14)
    assert np.linalg.norm(orthogonal.T @ np.linalg.matrix_power(T,n) @ orthogonal, 2) <= eigenvalues[cut]**n
    toy = np.array([[.75, .25], [.25, .75]])
    ht = np.sqrt([.98,.02])
    product, hp = toy, ht
    records = []
    for copies in range(1, 9):
        G, _, a = covariance_operator(product, hp, 1)
        norm = np.linalg.eigvalsh(G)[-1]
        rho = maximal_correlation(direct_joint(product, hp, 1))
        assert norm >= .5/a - 1e-12
        np.testing.assert_allclose(rho, maximal_correlation(direct_joint(toy, ht, 1)), atol=1e-12)
        if copies in (1, 4, 8):
            records.append((copies,norm,rho))
        if copies < 8:
            product, hp = np.kron(product, toy), np.kron(hp, ht)
    return records


if __name__ == "__main__":
    for copies, norm, rho in verify():
        print(f"copies={copies}, common-reference norm={norm:.8f}, marginal maximal correlation={rho:.8f}")
