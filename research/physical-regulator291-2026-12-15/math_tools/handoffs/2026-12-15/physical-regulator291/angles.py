"""Independent G4/G5 and conditional Fisher diagnostics. NumPy and SciPy."""
import numpy as np
from scipy.special import roots_legendre, logsumexp


def ptest():
    # Two spatial edges forming a loop on two vertices of the Q8 subgroup.
    # The finite transfer is only an algebraic check of the trace argument.
    q = np.vstack([np.eye(4),-np.eye(4)])
    prod = np.empty((8,8),dtype=int)
    for i, u in enumerate(q):
        for j, v in enumerate(q):
            w = np.r_[u[0]*v[0]-u[1:] @ v[1:],
                      u[0]*v[1:]+v[0]*u[1:]+np.cross(u[1:],v[1:])]
            prod[i,j] = np.argmax(q @ w)
    inv = np.argmax(q @ (q*np.array([1,-1,-1,-1])).T, axis=0)
    s,e = np.indices((8,8)).reshape(2,-1)
    R = q[prod[prod[np.arange(8)[:,None],np.arange(1,4)],inv[:,None]],1:]
    P = np.zeros((64,64))
    for a,b in zip(s,e):
        k = 8*prod[prod[a,s],inv[b]]+prod[prod[b,e],inv[a]]
        P[np.arange(64),k] += 1./64
    assert np.max(np.abs(P@P-P)) < 1e-14
    assert 1 < np.linalg.matrix_rank(P)<64
    beta = 2.7
    mag = np.exp(.31*(q[prod[s,e],0]-1))
    T = mag[:,None]*mag[None,:]*np.exp(beta*(q[s]@q[s].T+q[e]@q[e].T-2))
    assert np.max(np.abs(T@P-P@T)) < 1e-13 and np.min(np.linalg.eigvalsh(T))>0
    N = 7
    power = [np.linalg.matrix_power(T,j) for j in range(N+1)]
    Z = np.trace(P@power[N])
    D = np.sqrt(beta)*q[prod[e[None,:],inv[e][:,None]],1:]
    LX = np.einsum("ijk,ilk->ijl",D,R[s])
    LY = -np.einsum("ijk,jlk->ijl",D,R[s])
    H = (LX-LY)/2
    assert np.max(np.abs(H+H.transpose(1,0,2))) < 1e-13
    coeff = (T*(P@power[N-1]).T)/Z
    # The Gaussian perturbation in L has four real coordinates. Its covariance
    # on either side is computed by probing the four unit vectors.
    B = np.einsum("iaj,ikj->iak",q[prod[np.arange(4),inv[e][:,None]],1:],R[s])
    noise = B[:,None]+B[None,:]
    plus = np.sum(coeff*(np.sum((LX+LY)**2,axis=2)+np.sum(noise**2,axis=(2,3))))
    minus = 4*np.sum(coeff*np.sum(H**2,axis=2))
    assert abs(np.sum(coeff)-1.)<3e-14 and 0 < minus < plus
    cross = []
    for j in range(1,6):
        for a in range(3):
            K = H[...,a]*T
            cross.append(np.trace(K@power[j-1]@K@P@power[N-j-1])/Z)
    assert max(cross)<1e-14 and min(cross)<-1e-4
    print(f"G4 G5 rank(P)={np.linalg.matrix_rank(P)} 4Eh2={minus:.8f} "
          f"Eplus2={plus:.8f} cross=[{min(cross):.8g},{max(cross):.8g}] "
          f"opposite-sign={-min(cross):.8g}")


def fisher(order):
    # Exact SU(2) single-link densities with possible scalar sums of six staples.
    # Observation o hides the label k. The mixture weights are set here, not
    # inferred from an exterior marginal of a four-dimensional Wilson law.
    beta, M = 9., .41
    kappa = beta*np.array([2., 3., 4.5])
    hidden = np.array([[.56,.33,.11],[.09,.44,.47]])
    obs = np.array([.56,.44])
    x, w = roots_legendre(order)
    t = (x+1)*np.pi/2
    haar = w*np.sin(t)**2
    raw = kappa[:,None]*(np.cos(t)-1)
    logp = raw-logsumexp(raw+np.log(haar),axis=1)[:,None]
    joint = np.log(hidden)[:,:,None]+logp[None,:,:]
    po = logsumexp(joint,axis=1)
    cond = np.exp(joint-po[:,None,:])
    q = np.exp(po)*haar
    mixed = logsumexp(np.log(obs)[:,None]+po,axis=0)
    logj = 2*np.log(np.sinc(t/np.pi))
    jac = logj-1.5*np.log(beta)-np.log(2*np.pi**2)
    gauss = -1.5*np.log(2*np.pi*M)-beta*t**2/(2*M)
    logratio = po+jac-gauss
    score = -kappa[:,None]*np.sin(t)/np.sqrt(beta)
    adj = 2*(1./np.tan(t)-1./t)/np.sqrt(beta)+np.sqrt(beta)*t/M
    proj = (cond*score).sum(axis=1)
    def mean(u):
        return np.sum(obs[:,None]*q*u)
    D = mean(logratio)
    I = mean(po-mixed)
    Dmix = mean(mixed+jac-gauss)
    F = M*mean((proj+adj)**2)
    Ffull = M*mean((cond*(score+adj)**2).sum(axis=1))
    variance = M*mean((cond*(score-proj[:,None,:])**2).sum(axis=1))
    # Euclidean radial integration by parts with the sinc^2 Jacobian.
    full_score = proj+adj-np.sqrt(beta)*t/M
    ibp = np.max(np.abs(np.sum(q*(3.+np.sqrt(beta)*t*full_score),axis=1)))
    assert np.max(np.abs(q.sum(axis=1)-1))<3e-13
    assert max(abs(D-I-Dmix),abs(Ffull-F-variance),ibp)<3e-12
    assert D>I>0 and Ffull>F>2*D
    return np.array([D,I,Dmix,F,Ffull,ibp])


if __name__ == "__main__":
    assert __debug__
    ptest()
    a, b = fisher(128),fisher(256)
    assert np.max(np.abs(a-b)) < 2.e-12
    print("G1 G14 radial D,I,Dmix,F,Ffull,ibp", [f"{x:.10g}" for x in b])
