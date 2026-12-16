"""Small deterministic probability tables, no lattice sampling. Requires NumPy."""
from itertools import permutations, product
import math
import numpy as np

eps = 2e-10


def kl(p, q):
    a = p > 0
    assert (q[a] > 0).all()
    return float(p[a] @ np.log(p[a] / q[a]))


def entropy(p):
    return -kl(p, np.ones_like(p))


def transfer(nu, F, G, match, block):
    a, b = nu.sum(1), nu.sum(0)
    r = (F * G.T).sum()
    mi = kl(nu, np.outer(a, b))
    df = kl(nu, a[:, None] * F)
    dg = kl(nu, G.T * b[None, :])
    assert abs(math.log(r) - mi + df + dg - kl(nu, F * G.T / r)) < eps
    v = np.array([(nu * m).sum() for m in block])
    s = v.sum()
    win = nu * match / s
    x, y = win.sum(1), win.sum(0)
    loss = kl(win, x[:, None] * F) + kl(win, G.T * y[None, :])
    assert s * loss <= df + dg + 2 * entropy(np.array([s, 1-s])) + eps
    assert math.log(r) + (df + dg + 2*entropy(np.array([s, 1-s]))) / s + eps >= entropy(v / s)
    low = 0.0
    for m, val in zip(block, v):
        u = nu * m / val
        low += math.exp(-kl(u, u.sum(1)[:, None] * F) - kl(u, u.sum(0)[None, :] * G.T))
    assert low <= r + eps
    return df + dg


def tables():
    # Positive joint tests, no compatibility of opposite traversals.
    count = 0
    for d in (3, 4, 7, 9):
        i, j = np.indices((d, d))
        for k in range(1, 88):
            z = (1 + (k * i * j + 4 * j + i) % 17) ** 2
            a = 1 + ((k + 3) * i + (1 + k * i) * j) % 29
            b = 1 + (k * j + (i + 2) ** 2) % 13
            F, G = a / a.sum(1)[:, None], b / b.sum(1)[:, None]
            for m in (2, d):
                blocks = [(i % m == r) & (j % m == r) for r in range(m)]
                transfer(z / z.sum(), F, G, i % m == j % m, blocks)
                count += 1
    print("QO5–8 asymmetric positive tables", count)


def all_sweeps():
    # Three vertices, two edges on each side of the triangle. Binary gauge
    # flip at each endpoint, four gauge elements after discarding the kernel.
    edge = [(0,1), (0,1), (1,2), (1,2), (2,0), (2,0)]
    T = np.array(list(product([0,1], repeat=6)))
    ns = len(T)
    masks = sorted(set(sum((a[i]^a[j]) << (5-k) for k,(i,j) in enumerate(edge))
                       for a in product([0,1], repeat=3)))
    assert len(masks) == 4
    ids = np.arange(ns)
    rep = np.min([ids ^ g for g in masks], axis=0)
    cls = np.unique(rep)
    lift = (rep[:,None] == cls[None,:]).astype(float)
    C = lift / 2
    Pi = C @ C.T
    i, j = np.indices((ns, ns))
    d = len(cls)
    local = []
    for r in range(3):
        keep = [k for k in range(6) if k//2 != r]
        ring = [k for k in range(6) if k//2 == (r+1) % 3]
        local.append(((T[i][:,:,keep] == T[j][:,:,keep]).all(2),
                      (T[i][:,:,ring] == T[j][:,:,ring]).all(2)))
    c = 0
    different = 0
    for k in range(1, 16):
        p = 1.0 + ((k*rep + 3)**2 + k*rep**3) % 29
        p /= p.sum()
        p0 = p @ lift
        code = T[:,0] ^ T[:,1]
        b = code[cls]
        match = b[:,None] == b[None,:]
        blocks = [match & (b[:,None] == a) for a in (0,1)]
        f = np.eye(2)[code] * .9 + .05
        psi = np.sqrt(p)[:,None]*f
        assert np.max(np.abs(Pi @ psi - psi)) < eps
        cells = []
        for r,(outside, w) in enumerate(local):
            if k % 2:
                w = outside
            pcond = outside * p[None,:] / (outside @ p)[:,None]
            x = (T[:,2*r] << 1) + T[:,2*r+1]
            # Real marginal on (target,collar), and a perturbed local row.
            wc = w & (x[:,None] == x[None,:])
            ploc = outside * ((wc @ p)/(w @ p))[None,:]
            r0 = (k % 5) / 12
            query = (1-r0)*ploc + r0*outside/4
            assert np.max(np.abs(query.sum(1)-1)) < eps
            assert np.max(np.abs(query @ Pi-Pi @ query)) < eps
            E = kl(p[:,None]*pcond,p[:,None]*ploc)
            cost = kl(p[:,None]*pcond,p[:,None]*query)
            assert abs(cost - E - kl(p[:,None]*ploc,p[:,None]*query)) < eps
            P = np.sqrt(query * query.T)
            assert np.max(np.abs(P @ P - P)) < eps
            loss = np.sum((psi - P @ psi)**2)
            fee = np.sum(p[:,None] * (f - pcond @ f)**2)
            assert math.sqrt(loss) <= math.sqrt(fee) + math.sqrt(cost) + eps
            cells.append((pcond, query, P, cost, loss))
        for perm in permutations(range(3)):
            order = list(perm)
            if k % 3: order += order[::-1] + [order[0]]
            S,F,G,U = [np.eye(ns) for _ in range(4)]
            cost,loss = 0,0
            for pos in order:
                h,q,P,z,l = cells[pos]
                S,F,G,U = S @ h,F @ q,q @ G,P @ U
                cost,loss = cost+z,loss+l
            F0,G0 = C.T @ F @ C, C.T @ G @ C
            nu = p0[:,None]*(C.T @ S @ C)
            assert transfer(nu,F0,G0,match,blocks) <= 2*cost + eps
            ret = np.trace(F0 @ G0)
            gauged = sum((F * G[:,ids ^ g].T).sum() for g in masks)/4
            assert abs(gauged - ret) < eps
            assert np.max(U.T**2 - F*G.T) < eps
            sv = np.linalg.svd(C.T @ U @ C, compute_uv=False)
            assert sv @ sv <= ret + eps
            assert np.sum(psi**2) - np.sum((U @ psi)**2) <= 4*loss + eps
            defect = np.linalg.eigvalsh(psi.T @ psi)
            assert (1 - sv[:2]**2).mean() <= 4*loss + np.abs(defect-.5).sum()+eps
            different += abs(np.trace(F @ G)-ret) > 1e-6
            c += 1
    print("QO9–11 QO17–22 gauge quotient traversals", c, "raw deviations", different)
    assert c == 90 and different == 48

def maximal():
    # Full enumeration of ordered heat-bath paths. Supremum along the path
    # includes all intermediate times and both time orientations.
    T = np.array(list(product([0,1],repeat=3)))
    i,j = np.indices((8,8))
    counter = 0
    for k in range(1,10):
        p = (2 + (k+np.arange(8)**2+np.arange(8)*k)%31).astype(float)
        p /= p.sum()
        for bits in product(range(2),repeat=3):
            order = [0, 1, 2] + [x+b-3 if x+b>=3 else x+b for x,b in enumerate(bits)]
            y = np.arange(8)
            start = y.copy()
            pr = p.copy()
            gd = ((np.arange(8)+k)**2%19)/19
            fee = 0
            mx = np.zeros(8)
            for x in order:
                h = np.eye(8)[i,j] + np.eye(8)[i,j^(1<<x)]
                h *= p[None,:]/(h @ p)[:,None]
                fee += p @ ((gd-h @ gd)**2)
                start = np.repeat(start, 2)
                z = (y[:,None] ^ np.array([[0,1<<x]])).reshape(-1)
                pr = np.repeat(pr,2) * h[np.repeat(y,2),z]
                mx = np.maximum(np.repeat(mx,2), (gd[z]-gd[start])**2)
                y = z
            assert abs(pr.sum()-1)<eps
            assert pr @ mx <= 25*fee+eps
            counter += len(pr)
    print("QO13 exact path enumeration",counter)


def moving_origin():
    # Each side projects the origin separately. Uniform true root.
    diff = 0
    count = 0
    for d in (2,3,4,5):
        i,j = np.indices((d,d))
        states = np.column_stack((i.flatten(), j.flatten()))
        v = (states[:,0]-states[:,1])%d
        C = np.eye(d)[v]/math.sqrt(d)
        P = C@C.T
        for seed in range(17):
            rng = np.random.default_rng(seed+281)
            F = rng.uniform(.1,1.,(d*d,d*d))
            F /= F.sum(1, keepdims=True)
            G = rng.uniform(.1,1.,(d*d,d*d))
            G /= G.sum(1, keepdims=True)
            U = np.sqrt(F*G.T)
            q = np.trace(P@F@P@G)
            assert np.sum((C.T@U@C)**2)<=q+eps
            diff += abs(q - np.trace(P@F@G))>1e-6
            # Direct double group average.
            z = []
            for a in range(d):
                z.append(((states[:,0]+a)%d)*d+((states[:,1]+a)%d))
            r = sum((F[:,a]*G[:,b].T).sum() for a in z for b in z)/d**2
            assert abs(r-q)<eps
            # Powers on the compressed Hilbert space.
            V = C.T@U@C
            L = V.T@V
            g = np.linalg.eigvalsh(L)
            for n in (1,2,3,15,100):
                assert (1-g**n <= n*(1-g)+eps).all()
            count+=1
    assert diff>=60
    print("QO24–25 two projections",count,"single-projection errors",diff)


def pure_frame():
    # Parallel oriented edges with common endpoint gauge difference.
    for d in (2,5,11,53):
        k = .98*np.eye(d)+.02/d
        for n in (1,2,8):
            # Sum out the untested endpoints of the forward/reverse path.
            a = np.linalg.matrix_power(k, 2*n-1)
            trace_raw = np.trace(a @ a)
            trace_gauge = sum(np.trace((a @ a)[:,(np.arange(d)+x)%d]) for x in range(d))/d
            assert abs(trace_raw - (1+(d-1)*.98**(4*n-2))) < eps
            assert abs(trace_gauge - 1) < eps
            if d <= 11:
                x,y = np.indices((d,d))
                x,y = x.flatten(),y.flatten()
                F = np.linalg.matrix_power(k[y[:,None],x]*k[x,y],n)
                G = np.linalg.matrix_power(k[x[:,None],y]*k[x,y],n)
                P = ((x-y)[:,None] % d == (x-y) % d)/d
                assert abs(np.trace(F @ G)-trace_raw)<eps
                assert abs(np.trace(P @ F @ G)-1)<eps
    print("two parallel edges, projected return = 1",12)


if __name__ == "__main__":
    tables()
    all_sweeps()
    maximal()
    moving_origin()
    pure_frame()
