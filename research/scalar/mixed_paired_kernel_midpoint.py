"""Two-end Wilson response, its reflection covariance and spectral Fisher floor."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from itertools import product
from math import factorial

import numpy as np
from scipy.linalg import expm
from scipy.special import ive

if __package__:
    from .mixed_paired_fractional_scale import Interval as I
else:
    from mixed_paired_fractional_scale import Interval as I


def projected(transfer, response):
    outer = np.linalg.matrix_power(transfer,3)
    marked = transfer @ response @ transfer
    normalization = np.sum(outer*outer)
    mean = 2*np.sum(outer*marked)/normalization
    variance = 4*np.sum(marked*marked)/normalization-mean**2
    return mean,variance,2*marked/outer


def finite_transfer():
    a = np.array([[3.,.7,.2],[.7,1.9,.5],[.2,.5,1.5]])
    derivative = np.array([[.12,-.6,.22],[-.6,.34,.05],[.22,.05,-.4]])
    generator = np.array([[0.,.3,.2],[-.3,0.,-.05],[-.2,.05,0.]])
    c = derivative+generator@a-a@generator
    a2 = a@a
    a3 = a2@a
    c2 = a@c+c@a
    expected,variance,score = projected(a,c)
    laws = []
    means = []
    for length in (6,12):
        complement = np.linalg.matrix_power(a,length-3)
        density = a[:,:,None,None]*a[None,:,:,None]*a[None,None,:,:]*complement[:,None,None,:]
        z = np.trace(np.linalg.matrix_power(a,length))
        assert abs(density.sum()/z-1)<5e-15
        density /= z
        y = (c2/a2)[:,None,:,None]+(c2/a2)[None,:,None,:]-(c/a)[:,:,None,None]-(c/a)[None,None,:,:]
        conditional = (density*y).sum(axis=(1,2))/density.sum(axis=(1,2))
        assert np.max(abs(conditional-score))<3e-14
        laws.append(density)
        means.append((density*y).sum())
    assert abs(means[0]-expected)<2e-14
    root = 6*(means[0]-means[1])
    def entropy(t):
        frame = expm(t*generator)
        raw = frame@(a+t*derivative)@frame.T
        power = np.linalg.matrix_power(raw,6)
        return 2*np.log(np.trace(power))-np.log(np.trace(power@power))
    step = 2e-5
    assert abs((entropy(step)-entropy(-step))/(2*step)-root)<2e-10
    z = np.trace(a3@a3)
    cross = 0.
    for x in product(range(len(a)),repeat=6):
        weight = np.prod([a[x[i],x[(i+1)%6]] for i in range(6)])/z
        cross += weight*c[x[1],x[2]]/a[x[1],x[2]]*c[x[4],x[5]]/a[x[4],x[5]]
    assert abs(4*cross-expected**2-variance)<2e-13
    chi = np.sum(laws[0]*(laws[1]/laws[0]-1)**2)
    exact_chi = z*np.trace(np.linalg.matrix_power(a,18))/np.trace(np.linalg.matrix_power(a,12))**2-1
    assert abs(chi-exact_chi)<2e-14
    vals,vecs = np.linalg.eigh(a)
    diagonal = vecs.T@derivative@vecs
    logslope = np.diag(diagonal)/vals
    weights = vals**6/np.sum(vals**6)
    floor = 4*(weights@(logslope*logslope)-(weights@logslope)**2)
    optimal = np.zeros_like(a)
    for i,j in product(range(len(a)),repeat=2):
        if i!=j:
            optimal[i,j] = -diagonal[i,j]/(vals[j]-vals[i])
    optimal = vecs@optimal@vecs.T
    _,unitary,_ = projected(a,derivative+optimal@a-a@optimal)
    assert abs(unitary-floor)<1e-13 and variance>floor
    print(f"three-state transfer: short derivative={root:.9f}, projected variance={variance:.9f}, "
          f"spectral floor={floor:.9f}, four-end chi^2={chi:.9f}")


def bessel(n,beta):
    """Positive series with a geometric tail; beta is a positive even integer."""
    term = I((beta//2)**n)/factorial(n)
    total = term
    cutoff = 2*beta+16
    for k in range(1,cutoff+1):
        term = term*beta**2/(4*k*(k+n))
        total += term
    ratio = I(beta**2)/(4*(cutoff+1)*(cutoff+n+1))
    return total+I(0,(term*ratio/(1-ratio)).high)


def certified_compact(m,beta):
    """The exact endpoint optimum on the 2D SU(2) Wilson torus, with tail intervals."""
    assert m%6==0 and beta%2==0
    edges = (m//6)*2*m
    cutoff = max(24,beta//2+8)
    coefficients = [bessel(j,beta) for j in range(1,cutoff+3)]
    ratios = [value/coefficients[0] for value in coefficients]
    slopes = [edges*(I(j)/beta+coefficients[j+1]/coefficients[j]-ratios[1]) for j in range(cutoff)]
    ratios[0],slopes[0] = I(1),I(0)
    geometric = I(beta)/(2*(cutoff+2))
    assert ratios[1].high<1 and geometric.high<1
    def moments(power):
        flux = [rho.power(power*edges) for rho in ratios[:cutoff]]
        base = ratios[cutoff].power(power*edges)
        factor = geometric.power(power*edges)
        norm = edges*(I(cutoff)/beta+2)
        out = []
        for degree in range(3):
            moment = sum((w if degree==0 else w*t if degree==1 else w*t*t)
                         for w,t in zip(flux,slopes))
            magnitude = I(1) if degree==0 else norm.power(degree)
            rescale = I(1) if degree==0 else (1+I(1)/cutoff).power(degree)
            tail = base*magnitude/(1-factor*rescale)
            out.append(moment+I(-tail.high if degree==1 else 0,tail.high))
        return out
    z,s,v = moments(6)
    z2,s2,_ = moments(12)
    z3,_,_ = moments(18)
    variance = 4*(v/z-(s/z)*(s/z))
    slope = 12*(s/z-s2/z2)
    chi = z*z3/(z2*z2)-1
    return variance.sqrt(),slope,6*(chi*variance).sqrt()


def compact_quadrature(m,beta,nodes):
    """Haar radial integration with the actual divergence at both marked endpoints."""
    theta = np.pi*np.arange(1,nodes+1)/(nodes+1)
    weights = 2*np.sin(theta)**2/(nodes+1)
    dims = np.arange(1,55)
    chars = np.sin(theta[:,None]*dims)/np.sin(theta[:,None])
    dchars = (dims*np.cos(theta[:,None]*dims)-np.cos(theta[:,None])*chars)/np.sin(theta[:,None])
    edges = 2*m*(m//6)
    c = ive(dims,beta)
    vals = (c/c[0])**edges
    derivative = edges*((dims-1)/beta+ive(dims+1,beta)/c-c[1]/c[0])
    haar = np.sqrt(weights[:,None]*weights[None,:])
    transfer = ((chars*vals)@chars.T)*haar
    score = ((chars*(vals*derivative))@chars.T)*haar
    gradient = ((dchars*vals)@chars.T)*haar
    responses = [score]
    for j in (1,2,3):
        field = -np.sin(j*theta)/(2*beta)
        div = -j*np.cos(j*theta)/(2*beta)+2/np.tan(theta)*field
        endpoint = field[:,None]*gradient+.5*div[:,None]*transfer
        responses.append(endpoint+endpoint.T)
    a3 = np.linalg.matrix_power(transfer,3)
    marked = [transfer@b@transfer for b in responses]
    z = np.sum(a3*a3)
    means = np.array([2*np.sum(a3*b)/z for b in marked])
    gram = np.array([[4*np.sum(a*b)/z for a in marked] for b in marked])-np.outer(means,means)
    assert np.max(abs(means[1:]))<2e-11
    assert np.max(abs(gram[0,1:]))<2e-10
    base = np.sqrt(gram[0,0])
    chord = np.sqrt(gram[0,0]+2*gram[0,1]+gram[1,1])
    fit = -np.linalg.solve(gram[1:,1:],gram[0,1:])
    best = np.sqrt(gram[0,0]+fit@gram[0,1:])
    assert np.max(abs(fit))<1e-5
    return base,chord,best


if __name__=="__main__":
    finite_transfer()
    for m,beta in ((6,32),(12,128)):
        sd,slope,bound = certified_compact(m,beta)
        print(f"2D SU(2) m={m}, beta={beta}; rigorous spectral intervals")
        for key,value in (("min_sd",sd),("slope",slope),("bound",bound)):
            unit = Decimal("1e-17")
            lo = value.low.quantize(unit,rounding=ROUND_FLOOR)
            hi = value.high.quantize(unit,rounding=ROUND_CEILING)
            print(f"  {key}=[{lo},{hi}]")
        for nodes in (18,24,30):
            raw,chord,minimum = compact_quadrature(m,beta,nodes)
            assert abs(raw-float(sd.low))<3e-10 and abs(minimum-raw)<1e-11
            print(f"  Haar nodes={nodes}: raw={raw:.11f}, one chord={chord:.11f}, best={minimum:.11f}")
