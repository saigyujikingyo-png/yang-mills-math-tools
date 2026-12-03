"""Finite displacements, spatially reflected probes and exact-model controls."""
from pathlib import Path
import hashlib
import math
import numpy as np
from scipy.special import kv


def close(a, b, tol=2e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def clipped(p, k, step, B, lower):
    """p is a subprobability. lower can omit entire regions without extrapolation."""
    M = len(p)
    x = (np.arange(M)-M//2)*step
    half = M*step/2
    eps = B/(half-B)
    chi = np.sign(x)*np.minimum(abs(x),eps*(half-abs(x)))
    dx = k*step
    assert B < half and np.min(lower) >= 0 and np.max(lower-p) <= 1.e-12
    right = np.roll(chi,-k)
    plus = (right-chi)/dx + eps
    gain = B*B-.5*(chi**2+right**2)
    assert min(plus.min(),gain.min()) >= -1e-10
    a = lower@plus-eps
    b = B*B-lower@gain
    t = max(0.,a)/b
    f = t*chi
    u = np.roll(f,-k)
    direct = .25*(p@(2*(u-f)/dx-.5*(f*f+u*u)))
    robust = .25*(2*t*a-t*t*b)
    assert robust <= direct+1.e-11
    return robust,direct


def bound(p, k, step, B, lower, c):
    w = p.sum()
    h = k*step
    v = np.sqrt(p)
    rho = v@np.roll(v,k)/w
    assert 0 < w <= 1.+1e-12
    assert abs(c) <= 1-w+w*rho+2.e-12
    freq = 2*np.pi/len(p)
    b = abs(p@np.exp(1j*freq*np.arange(len(p))))/w
    r = math.sqrt((1-b*b)/(1-b*b+(b*math.sin(k*freq/2))**2))
    assert rho <= r+1e-11
    weyl = 2*w*(1-r)/h**2
    robust,direct = clipped(p,k,step,B,lower)
    target = 2*(1-c.real)/h**2
    assert max(direct,weyl) <= target+1.e-9
    return np.array([target,weyl,robust])


def gaussian(T, remote=False, massless=False):
    step = 1/math.sqrt(T)
    N = math.ceil((32+2*math.sqrt(T))/step)
    x = np.arange(-N,N)*step
    p = np.exp(-2*x*x/(T if massless else 1.))
    p /= p.sum()
    if remote:
        lag = round((8+math.sqrt(T))/step)
        p = .9*p+.05*(np.roll(p,lag)+np.roll(p,-lag))
    v = np.sqrt(p)
    B = 2.
    lower = p*(abs(x) <= B-step)
    tests = bound(p,1,step,B,lower,v@np.roll(v,1))
    return np.r_[tests,1/(4*(p@(x*x)))]


def spin_ring(n=8, lam=math.sqrt(.5), width=1):
    """Enumerate a reversible ring, including both boundary sites of each strip."""
    sig = ((np.arange(2**n)[:,None] >> np.arange(n)) & 1)*2.-1
    weight = np.prod((1+lam*sig*np.roll(sig,-1,axis=1))/2,axis=1)
    close(weight.sum(),1+lam**n)
    weight /= weight.sum()
    s1 = np.roll(sig,-width,axis=1)
    g = np.stack([sig+s1,sig*s1],axis=-1)
    if width == 2:
        g[:,:,0] += np.roll(sig,-1,axis=1)
    h = np.roll(g,-width,axis=1)-g
    Q = np.einsum('i,ij,ik->jk',weight,h[:,0],h[:,0])
    H = np.einsum('i,ia,ijb->jab',weight,h[:,0],h)
    symbol = np.fft.fft(H,axis=0).real
    close(np.fft.fft(H,axis=0).imag,0.)
    L = np.linalg.inv(np.linalg.cholesky(Q))
    largest = np.linalg.eigvalsh(L@symbol@L.T).max()
    kap = (2*width*(n//width)/(n//width-2)
           if n%(2*width)==0 else 8*width-2)
    assert largest <= kap+1.e-10
    if n == 8 and width == 1:
        close(symbol[1,0,0]/Q[0,0],15/7)
    thin = s1-sig
    tk = np.einsum('i,i,ij->j',weight,thin[:,0],thin)
    assert np.fft.fft(tk).real.max() <= 2*(2*width-1)*tk[0]+1e-10
    m = sig[:,n//2]+.4*sig[:,n//2+1]-.15*sig[:,n//2-1]
    d = weight@(m*m)
    u = np.roll(sig,-1,axis=1)
    shifted = u[:,n//2]+.4*u[:,n//2+1]-.15*u[:,n//2-1]
    c = weight@(m*shifted)/d
    shared = np.einsum('i,ija->ja',weight*m,h)
    proj = shared@np.linalg.inv(Q)
    p = (shared*proj).sum(axis=1)/(d*kap)
    bound(p,1,.5,1.,p,c)
    cross = np.einsum('i,ija->ja',weight*(m-shifted),h)
    v = cross@np.linalg.inv(Q)
    gain = np.sum(2*cross*v-v*(v@Q))
    assert gain <= 2*d*kap*(1-c)+1e-10
    # The optimal coefficients are used for this deterministic identity only.
    return largest,kap,p.sum(),gain/(2*d*kap),1-c


def angular_alias(q):
    """A discrete rotation average of a four-dimensional massless covariance."""
    b = 3.
    T = 1/math.tan(2*np.pi/q)
    ang = 2*np.pi*np.arange(q)/q
    u = .4*np.cos(ang)
    v = .4*np.sin(ang)
    t = T+u[:,None]+u
    x = v[:,None]-v
    def read(t,x):
        return 1/(t*t+x*x)-1/(t*t+x*x+1)
    D = read(t,x).mean()
    step = 2*np.pi/q
    close(read(t+T*(math.cos(step)-1),x+T*math.sin(step)).mean(),D)
    # Work in high precision. At the origin each angle sum has an alias of order q.
    import mpmath as mp
    mp.mp.dps = 65
    a = mp.mpf(2)*mp.pi/q
    tt = 1/mp.tan(a)
    # Test the analytic derivative bound after scaling the positive measure to mass <= 1.
    r = (4*b/(tt*mp.cos(a/2)))**q
    assert r < 1
    xs = [mp.mpf('.4')*mp.sin(k*a) for k in range(q)]
    ts = [mp.mpf('.4')*mp.cos(k*a) for k in range(q)]
    d2 = mp.mpf(0)
    for j in range(q):
        for k in range(q):
            X,Y = tt+ts[j]+ts[k], xs[j]-xs[k]
            r2 = X*X+Y*Y
            c1,c2 = 2*tt*Y, 2*tt*(tt-X)
            d2 += (2*c1*c1*(r2**-3-(r2+1)**-3)
                   -c2*(r2**-2-(r2+1)**-2))
    d2 /= q*q
    cap = 2*q*q*r*(1+r)/(1-r)**3
    # The value at t=2b is below 1 here.
    assert abs(d2) <= cap+mp.mpf('1e-58')
    return float(abs(d2)),float(cap)


def matching_free_fields():
    """Match a whole finite list exactly in linear algebra, check in high precision."""
    import mpmath as mp
    with mp.workdps(65):
        radii = [mp.mpf(i) for i in (1,2,3,4,6)]
        masses = [mp.mpf(i)/4 for i in (1,2,3,4,6,9)]
        def values(m):
            return [mp.mpf(1)]+[m*mp.besselk(1,m*r)/r if m else r**-2 for r in radii]
        cols = mp.matrix([values(m) for m in masses]).T
        zero = mp.matrix(values(0))
        c = mp.lu_solve(cols,zero)
        a = mp.matrix([max(z,0) for z in c])
        b = mp.matrix([max(-z,0) for z in c])
        total = mp.fsum(a)
        assert min(c) < 0 < max(c)
        diff = mp.norm((cols*a-cols*b-zero)/total,mp.inf)
        assert diff < mp.mpf('1.e-57')
        return float(1/total),float(diff),[float(u) for u in c]


def betting():
    """Classical fair signs versus reusing one random sign indefinitely."""
    live = {0:1.}
    rejected = 0.
    for n in range(1,41):
        nxt = {}
        for good,w in live.items():
            for add in (0,1):
                s = good+add
                if 3**s >= 20*2**n:
                    rejected += w/2
                else:
                    nxt[s] = nxt.get(s,0)+w/2
        live = nxt
    close(rejected+sum(live.values()),1)
    assert rejected <= .05 and 1.5**7 < 20 < 1.5**8
    return rejected,.5


def archive():
    """Descriptive only. Fixed bare yz difference at t=0 and ±1."""
    folder = Path(__file__).resolve().parents[4]/"scalar"/"mixed_paired_cover_probe_data"
    if not (folder/"chain0_draw16.f32").is_file():
        print("optional Wilson archive absent")
        return
    def mul(a,b):
        x,y = a[...,1:],b[...,1:]
        s = a[...,0]*b[...,0]-np.sum(x*y,axis=-1)
        v = a[...,:1]*y+b[...,:1]*x+np.cross(x,y)
        return np.concatenate([s[...,None],v],axis=-1)
    def measure(u):
        uy,uz = u[...,2,:],u[...,3,:]
        face = np.sum(mul(uy,np.roll(uz,-1,axis=2))*mul(uz,np.roll(uy,-1,axis=1)),axis=-1)
        g = np.roll(face,-1,axis=2)-face
        h = np.roll(g,-1,axis=3)-g
        fp,fm = np.roll(g,-1,axis=0),np.roll(g,1,axis=0)
        diff = (fp+fm)/2-np.roll((fp+fm)/2,-1,axis=3)
        close(np.sum(h,axis=3),0.)
        # Multiply the original Cauchy witness by -1/64, no division by sample D.
        score = 2*(-1/64)*np.mean(h*diff)-np.mean(h*h)/64**2
        return np.r_[np.mean(fp*fm),np.mean(h*h),np.mean(h*diff),score,
                     [np.mean(h*np.roll(h,-i,axis=3)) for i in range(12)]]
    digest = hashlib.sha256()
    chains = []
    rng = np.random.default_rng(314159)
    gauge = 0.
    for i in range(8):
        pair = []
        for draw in (16,48):
            raw = (folder/f"chain{i}_draw{draw}.f32").read_bytes()
            digest.update(raw)
            u = np.frombuffer(raw,dtype="<f4").reshape(6,12,12,12,4,4).astype(float)
            u /= np.linalg.norm(u,axis=-1,keepdims=True)
            val = measure(u)
            if draw == 16:
                g = rng.normal(size=u.shape[:-2]+(4,))
                g /= np.linalg.norm(g,axis=-1,keepdims=True)
                star = np.array([1.,-1.,-1.,-1.])
                uu = np.stack([mul(mul(g,u[...,k,:]),np.roll(g,-1,axis=l)*star)
                               for k,l in enumerate((0,3,2,1))],axis=-2)
                gauge = max(gauge,abs(val-measure(uu)).max())
            pair.append(val)
        chains.append(np.mean(pair,axis=0))
    assert digest.hexdigest()=="9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
    assert gauge < 1.e-12
    means = np.mean(chains,axis=0)
    close(means[4:].sum(),0.)
    print("archive D, H0, overlap, local score",means[:4])
    print("chain descriptive SE",np.std(chains,axis=0,ddof=1)[:4]/math.sqrt(8))
    print("sample Gram peak/H0, gauge error",np.fft.fft(means[4:]).real.max()/means[1],gauge)


if __name__ == "__main__":
    np.set_printoptions(precision=10)
    print("ring: maximum Gram, cap, weight, measured loss lower, exact loss")
    for n,lam,w in ((8,math.sqrt(.5),1),(10,.35,1),(12,.65,2),(11,.35,2)):
        print(n,w,*spin_ring(n,lam,w))
    for args in ({},{"remote":True},{"massless":True}):
        print("Gaussian: displacement, Weyl, clipped, untruncated moment",args)
        for T in (16,64,256,1024):
            print(T,gaussian(T,**args))
    print("finite angles: alias and bound", angular_alias(112))
    print("massless fraction, fitted error, signed weights", matching_free_fields())
    print("crossing by row 40: fresh signs, repeated sign", betting())
    archive()
