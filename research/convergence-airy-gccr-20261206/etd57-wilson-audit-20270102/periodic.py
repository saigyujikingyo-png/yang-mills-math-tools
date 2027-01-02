"""PE. Finite insertion and reflection identities and geometry checks."""
import numpy as np


def geometry(m,w,lengths):
    j = 4
    assert 4*j <= m <= min(lengths) and w <= m//4
    t = m-w
    q = j
    while 2*q <= t:
        q *= 2
    caps = [(t,q)]
    while caps[-1][0]+w < max(lengths):
        q *= 2
        caps.append((q,q))
    L = list(lengths)
    for t,q in caps[-2::-1]:
        for i in range(4):
            if L[i] <= t+w:
                continue
            assert all(2*j <= s <= 4*q for k,s in enumerate(L) if k != i)
            assert q <= t and L[i]-w >= t
            L[i] = t+w
    assert L == [m]*4


def insertion(rng, n):
    # Two independent time-link labels, with adjoint reflection.
    h = rng.uniform(.1,1,(n,n))
    t = h @ h.T
    lam, s = np.linalg.eigh(t)
    t /= lam[-1]
    om = abs(s[:,-1])
    pi = np.outer(om,om)
    alpha = lam[-2]/lam[-1]
    assert np.linalg.norm(t@om-om)<1e-12

    def obs():
        u = rng.uniform(-1,1,(2,n,n))+1j*rng.uniform(-1,1,(2,n,n))
        u /= np.max(abs(u))
        a = t*u.mean(axis=0)
        aa = t*(abs(u)**2).mean(axis=0)
        m = om @ a @ om
        var = (om @ aa @ om)-abs(m)**2
        assert np.linalg.norm(a,2) <= 1+1e-12
        vec = a@om-m*om
        assert np.linalg.norm(vec)**2 <= var+1e-12
        return a,m,vec,var

    a, ma, va, da = obs()
    b, mb, vb, db = obs()
    for k in (1,2,5,12):
        pk = np.linalg.matrix_power(t,k)
        ref = om @ a.conj().T @ pk @ b @ om - ma.conjugate()*mb
        assert abs(ref - np.vdot(va,pk@vb))<1e-12
        assert abs(ref) <= alpha**k*np.sqrt(da*db)+1e-12
        avg = np.trace(a@pk)/np.trace(t@pk)
        assert abs(avg-ma) <= 4*np.log(np.trace(pk))+1e-12
        assert np.linalg.norm(pk-pi,2)<=alpha**k+1e-12


if __name__ == "__main__":
    rng = np.random.default_rng(578)
    for m in range(16, 145):
        for w in (0,m//8,m//4):
            for a in (m,m+1,2*m,10**7*m+3):
                geometry(m,w,[m,2*m+1,a,3*m])
    for n in (2,4,8,16):
        for _ in range(10):
            insertion(rng,n)
    print("PE: 1548 cap schedules, 160 positive-transfer controls with complex insertions")
