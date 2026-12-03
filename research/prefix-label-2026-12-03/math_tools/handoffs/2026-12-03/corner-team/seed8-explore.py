"""Check the conditional-output factorization, Fourier weights and free fields."""

from math import exp, log, pi, sqrt
import numpy as np
from scipy.special import j0
from scipy.integrate import quad


def adj(a):
    return a.conj().T


def random_matrix(rng, n, m):
    return (rng.normal(size=(n,m))+1j*rng.normal(size=(n,m)))/sqrt(2*n)


def close(a,b):
    assert np.allclose(a,b,atol=5e-10,rtol=5e-10)


def finite_trial(rng):
    n,m,k = 9,7,4
    a,b = (random_matrix(rng,n,m) for _ in range(2))
    q,delta = .73,.2
    d = adj(b)@b-q*adj(a)@a
    vals,z = np.linalg.eigh(d)
    good = z[:,vals<=delta]
    stacked = np.vstack([sqrt(q)*a, sqrt(delta)*np.eye(m)])
    w = (b@good)@np.linalg.pinv(stacked@good)
    c = b-w@stacked
    assert np.linalg.norm(w,2) <= 1+1e-10
    close(c@good,0)
    assert np.linalg.matrix_rank(c,tol=1e-9) == np.count_nonzero(vals>delta)
    # Arbitrary independent spectator law, including sharply unequal weights.
    p = rng.dirichlet(np.array([.01,.1,1.,5.]))
    aa,bb = (np.kron(x,np.sqrt(p)[:,None]) for x in (a,b))
    close(adj(bb)@bb-q*adj(aa)@aa,d)
    # Verify the two independent residual readings exactly on finite pin laws.
    prob = rng.dirichlet(np.ones(n))
    obj = (random_matrix(rng,n,k),random_matrix(rng,n,k))
    u,v = (np.linalg.qr(x)[0] for x in obj)
    ell = random_matrix(rng,k,k)
    ell /= max(1., np.linalg.norm(ell,2))
    pin = np.sqrt(prob)[:,None]
    x,y,uf,vf = (x0/pin for x0 in (a,b,u,v))
    mean = (b-sqrt(q)*u@ell@adj(v)@a)/pin
    # Each conditional half-arm has two equally likely opposite fluctuations.
    noise = random_matrix(rng,n,m)
    expected = np.zeros_like(y)
    for i in range(n):
        for j in range(n):
            for sign_y in (-1.,1.):
                for sign_x in (-1.,1.):
                    pred = (uf[i]@ell@vf[j].conj())*(x[j]+sign_x*noise[j])
                    expected[i] += prob[j]*(y[i]+sign_y*noise[i]-sqrt(q)*pred)/4
    close(expected,mean)
    close(np.sum(prob[:,None]*abs(expected)**2),np.linalg.norm(b-sqrt(q)*u@ell@adj(v)@a)**2)
    return np.count_nonzero(vals>delta)


def sinc(x):
    return np.sinc(x/pi)


def angular_sum(L,r,theta):
    k = np.arange(1,L,dtype=float)
    series = (1-k/L)*np.cos(k*theta)*(sinc(k*r)-sinc(r*np.hypot(k,1.)))
    return 2*(1-sinc(r))+4*np.sum(series)


def weight(r,theta):
    if r == 0:
        return 0.
    k = np.arange(-int(r/(2*pi))-3,int(r/(2*pi))+4)
    z = theta+2*pi*k
    z = z[abs(z)<r]
    return 2*pi/r*np.sum(1-j0(np.sqrt(r*r-z*z)))


def angular_integral(L,r,theta):
    def term(z):
        x = (z-theta+pi)%(2*pi)-pi
        f = L*(sinc(L*x/2)/sinc(x/2))**2
        return f*(1-j0(sqrt(max(0.,r*r-z*z))))/r
    return quad(term,-r,r,epsabs=1e-11,epsrel=1e-11,limit=800)[0]


def angular_trials():
    tests = 0
    biggest = 0.
    for r in (.03,.4,.7,1.25,pi,2*pi,2*pi+.07,9.13,31.87):
        for theta in (0.,.4,1.3):
            target = weight(r,theta)
            assert (target>0)==(r>theta)
            for L in (1,4,13,31,128,1024):
                finite = angular_sum(L,r,theta)
                if L<=31:
                    close(finite,angular_integral(L,r,theta))
                bound = (1+1/pi)*(1+2*pi*pi*log(pi*L))/L
                assert finite >= -1e-10
                assert abs(finite-target) <= bound+1e-10
                biggest = max(biggest,abs(finite-target)/bound)
                tests += 1
    return tests,biggest


def energies(P,m):
    k = 2*pi*np.fft.fftfreq(P)
    z = 4*np.sin(k/2)**2
    return k,np.sqrt(m*m+z[:,None,None]+z[None,:,None]+z[None,None,:])


def log_x(P,m):
    _,om = energies(P,m)
    f = lambda t: -np.log(-np.expm1(-t*om)).sum()
    t = 4*log(P)
    return f(t)+f(2*P-t)-2*f(P)


def free_check(P):
    h,t0,E = 1.,.5,.65
    q = exp(-h*E)
    k,om = energies(P,1.)
    # Bound the positive part by the trace of the backward rank-one summand.
    denom = 2*om*(-np.expm1(-P*om))
    shift = .75
    back = np.exp(-(P-2*t0-2*shift-h)*om)*(1-q*np.exp(-h*om))
    bound = np.max(back*(1+np.exp(-2*shift*om))/denom)
    # The conditional bridge is a regression on two endpoint values.
    def arms(t):
        den = -np.expm1(-P*om)
        return (np.exp(-t*om)*(-np.expm1(-(P-2*t)*om))/den,
                np.exp(-(P/2-t)*om)*(-np.expm1(-2*t*om))/den)
    a0,b0 = arms(t0)
    a1,b1 = arms(t0+h/2)
    cov_xx = (1+np.exp(-P*om))/denom
    cov_xy = 2*np.exp(-P*om/2)/denom
    close((a0*a0+b0*b0)*cov_xx+2*a0*b0*cov_xy,
          (np.exp(-2*t0*om)+np.exp(-(P-2*t0)*om))/denom)
    mul = np.exp(-h*(om-E)/2)
    assert np.max(mul)<1.
    # Subtract the two almost equal forward coefficients analytically.
    y = np.exp(-(P/2-t0-h/2)*om)*(-np.expm1(-h*om))/(-np.expm1(-P*om))
    x = -np.exp(-P*om/2)*y
    close(x,a1-sqrt(q)*mul*a0)
    close(y,b1-sqrt(q)*mul*b0)
    witness = np.mean(y*y*(-np.expm1(-P*om))/(2*om))
    assert witness < 10*exp(-P)
    # For a gap of 1/P, a fixed six-step short-time combination gives
    # positive excess for a positive fraction of the longitudinal modes.
    _,om = energies(P,1/P)
    degree = 6
    filt = lambda energy: ((np.exp(-energy/degree)-exp(-4/degree))/(1-exp(-4/degree)))**degree
    forward = np.exp(-2*t0*om)*(np.exp(-h*om)-q)*filt(om)**2
    backward = np.exp(-(P-2*t0-h)*om)*(1-q*np.exp(-h*om))*filt(-om)**2
    excess = ((forward+backward)/(2*om*(-np.expm1(-P*om)))).mean(axis=(1,2))
    excess *= (2*np.sin(k/2))**4
    count = int(np.sum(excess>1e-8))
    assert count>0
    return bound,witness,count,np.max(excess)


if __name__=="__main__":
    rng = np.random.default_rng(20261208)
    vals = [finite_trial(rng) for _ in range(40)]
    print("40 finite factorizations, spectator embeddings and pin tests, rank interval",min(vals),max(vals))
    count,worst = angular_trials()
    print("%d angular tests, maximum error/bound %.8g"%(count,worst))
    print("P    backward_bound    pin_residual    soft_count   max_excess      active_logX    spectator_logX")
    for P in (16,24,32,48,64,96):
        bound,witness,n,peak = free_check(P)
        print("%2d     %.4e     %.4e        %2d         %.4e      %.4g       %.5g"%
              (P,bound,witness,n,peak,log_x(P,1.),log_x(P,.25)))
