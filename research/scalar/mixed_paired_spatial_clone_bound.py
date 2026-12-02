"""Exact finite sums for conditional cloning of the Hellinger and KL numerators."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import iv


DEFAULT = Path(__file__).with_suffix(".json")


def weights(kind, p, q):
    """Weight, p partial derivative, q partial derivative. H includes its factor 1/2."""
    p, q = np.broadcast_arrays(np.asarray(p, dtype=float), np.asarray(q, dtype=float))
    if np.any(p <= 0) or np.any(q <= 0):
        raise ValueError("Positive densities are required")
    if kind == "H":
        a, b = np.sqrt(p), np.sqrt(q)
        w = .5 / (a+b)**2
        return w, -w/(a*(a+b)), -w/(b*(a+b))
    if kind != "KL":
        raise ValueError("Unknown divergence")
    h = np.empty_like(p)
    deriv = np.empty_like(p)
    u = (p-q)/q
    near = np.abs(u) < .02
    poly = np.array([(-1.)**j/((j+1)*(j+2)) for j in range(13)])
    h[near] = np.polynomial.polynomial.polyval(u[near], poly)
    deriv[near] = np.polynomial.polynomial.polyval(u[near], np.arange(1,13)*poly[1:])
    v = u[~near]
    h[~near] = ((1+v)*np.log1p(v)-v)/v**2
    deriv[~near] = (2*v-(2+v)*np.log1p(v))/v**3
    return h/q, deriv/q**2, -(h+(1+u)*deriv)/q**2


def conditional_library(a, k, x, n):
    """Law of the n-row conditional Ising heat-bath mass assigned to +."""
    if k < 2 or n < 1 or x not in (-1, 1) or not 0 < a < 1:
        raise ValueError("Require 0<a<1, k>=2, n>=1 and x in {-1,+1}")
    probs = np.zeros(3)
    for left, right in product((-1,1), repeat=2):
        i = 1 + (left+right)//2
        probs[i] += ((1+a**(k-1)*x*left)*(1+a**(k-1)*x*right)
                     *(1+a*a*left*right)/(4*(1+a**(2*k))))
    assert abs(probs.sum()-1) < 1e-14
    counts = np.array([1.])
    for _ in range(n):
        counts = np.convolve(counts, probs)
    c = 2*a**k/(1+a**(2*k))
    m = .5*(1+2*a/(1+a**2)*np.arange(-n,n+1)/n)
    assert abs(np.dot(counts,m)-(1+x*c)/2) < 2e-13
    return m, counts


def population(kind, p_mass, p_probs, q_mass, q_probs, p_true, q_true):
    """Pair libraries are independently drawn here. Results are deterministic expectations."""
    probs = p_probs[:,None]*q_probs[None,:]
    p_lib, q_lib = p_mass[:,None], q_mass[None,:]
    out = dict(exact=0., positive=0., clone_upper=0., clone_lower=0.)
    for i in (0, 1):
        p, q = (p_true, q_true) if i==0 else (1-p_true,1-q_true)
        P, Q = (p_lib,q_lib) if i==0 else (1-p_lib,1-q_lib)
        w, wp, wq = weights(kind,P,Q)
        d2 = (p-q)**2
        out["exact"] += d2*float(weights(kind,p,q)[0])
        out["positive"] += np.sum(probs*(P-Q)**2*w)
        out["clone_upper"] += d2*np.sum(probs*w)
        # Expectation of a fourth independent source yields p, q below.
        out["clone_lower"] += d2*np.sum(probs*(w+(p-P)*wp+(q-Q)*wq))
    if not out["clone_lower"] <= out["exact"]+3e-13 <= out["clone_upper"]+6e-13:
        raise ArithmeticError("Cloning inequalities failed")
    assert out["positive"] + 2e-12 >= out["exact"]
    return {k:float(v) for k,v in out.items()}


def benchmark(a=.5, k=6, blocks=64, sizes=(1,4,16,32)):
    c = 2*a**k/(1+a**(2*k))
    truth = dict(c=c, H_sum=blocks*.5*c*c/(1+np.sqrt(1-c*c)),
                 KL_sum=blocks*c*np.arctanh(c), purity=(1-.5*c*c)**blocks)
    target_plus = .5*(1+c)
    table = {}
    for n in sizes:
        row = {}
        for kind in ("H","KL"):
            by_size = {}
            for s in (n, 2*n, 4*n):
                plus, probs = conditional_library(a,k,1,s)
                minus, opposite = conditional_library(a,k,-1,s)
                same = population(kind,plus,probs,plus,probs,target_plus,target_plus)
                diff = population(kind,plus,probs,minus,opposite,target_plus,1-target_plus)
                by_size[s] = {key:blocks/2*(same[key]+diff[key]) for key in same}
                assert same["clone_upper"] == same["clone_lower"] == 0
                assert same["positive"] > 0
            assert abs(by_size[n]["exact"] - truth[kind+"_sum"]) < 3e-14
            row[kind] = dict(truth=by_size[n]["exact"], positive_4n=by_size[4*n]["positive"],
                             clone_lower_n=by_size[n]["clone_lower"],
                             clone_upper_n=by_size[n]["clone_upper"],
                             clone_upper_2n=by_size[2*n]["clone_upper"])
        table[str(n)] = row
    return dict(time_half=k, blocks=blocks, tanh_J=a, truth=truth, table=table)


def rare_denominator(eps=1e-5):
    """One shared auxiliary label in each (P,Q) pair, with no dependence across folds."""
    p, q = np.array([eps,.6]), np.array([eps,.4])
    mean_p, mean_q = p.mean(), q.mean()
    rows = {}
    for kind in ("H","KL"):
        exact = positive = upper = upper_two = lower = 0.
        for P,Q,a,b in ((p,q,mean_p,mean_q),(1-p,1-q,1-mean_p,1-mean_q)):
            w,wp,wq=weights(kind,P,Q)
            exact+=(a-b)**2*float(weights(kind,a,b)[0])
            positive+=float(np.mean((P-Q)**2*w))
            upper+=(a-b)**2*float(w.mean())
            lower+=(a-b)**2*float(np.mean(w+(a-P)*wp+(b-Q)*wq))
            averaged_p=(P[:,None]+P[None,:])/2
            averaged_q=(Q[:,None]+Q[None,:])/2
            upper_two+=(a-b)**2*float(weights(kind,averaged_p,averaged_q)[0].mean())
        assert lower <= exact <= positive < upper_two < upper
        rows[kind]=dict(exact=exact, positive=positive, clone_one=upper,
                        clone_two=upper_two, lower=lower)
    return rows


def shared_parent(amplitude=.8, eigen=.75, steps=2):
    """Two conditionally independent branches out of one initially stationary hidden state."""
    product_expectation = 0.
    for ancestor, s, t in product((-1,1), repeat=3):
        prob = .5*(1+eigen**steps*ancestor*s)/2*(1+eigen**steps*ancestor*t)/2
        product_expectation += prob*amplitude**2*s*t/4
    assert abs(product_expectation-amplitude**2*eigen**(2*steps)/4) < 1e-14
    # Count the + and - masses, and use the *known exact* denominator.
    return {kind: float(2*product_expectation*weights(kind,.5,.5)[0])
            for kind in ("H","KL")}


def exact_su2(h):
    """A genuine one-plaquette SU(2) Wilson field, e conditioned on its three-edge staple."""
    def z(s):
        return 2*iv(1,s)/s
    return dict(h=h, old_single_H=float(1-z(h/2)**2/z(h)),
                old_single_KL=float(h*iv(2,h)/iv(1,h)), true=0, clone=0,
                reciprocal_inflation_common_denominator_only=float(z(h)**2))


def enumerate_periodic_chain(a=.5,k=6):
    """Independent check of the neighbor conditional from all 2^(2k) Wilson-spin paths."""
    total=0.
    masses=np.zeros((2,2,2,2))
    for path in product((-1,1),repeat=2*k):
        field=np.array(path)
        w=float(np.prod(1+a*field*np.roll(field,1)))
        total+=w
        index=tuple((s+1)//2 for s in (path[0],path[k],path[k-1],path[k+1]))
        masses[index]+=w
    generator=np.array([[1+a,1-a],[1-a,1+a]])
    assert abs(np.trace(np.linalg.matrix_power(generator,2*k))-total) < 2e-10*total
    true=0.
    for j,x in enumerate((-1,1)):
        law=masses[j]/masses[j].sum()
        for i,s in enumerate((-1,1)):
            for h,t0 in enumerate((-1,1)):
                factor=((1+a**(k-1)*x*s)*(1+a**(k-1)*x*t0)*(1+a*a*s*t0)
                        /(4*(1+a**(2*k))))
                true=max(true,abs(float(law[:,i,h].sum())-factor))
    assert true < 2e-13
    return dict(paths=2**(2*k),max_neighbor_mass_error=true)


def calculus_selfcheck():
    for p,q in ((.23,1.4),(1.,1.),(1.00000001,1.),(.45,.449),(.99,.025)):
        for kind in ("H","KL"):
            measure = ((lambda t: np.sqrt(t*(1-t))/np.pi) if kind=="H" else (lambda t: 1-t))
            w,wp,wq=map(float,weights(kind,p,q))
            def integral(derivative):
                def fn(t):
                    v=q+(p-q)*t
                    if derivative==0:
                        return measure(t)/v
                    return -measure(t)*(t if derivative==1 else 1-t)/v**2
                return quad(fn,0,1,epsabs=1e-12,epsrel=1e-13,limit=200)[0]
            for i,est in enumerate((w,wp,wq)):
                assert abs(est-integral(i)) < 3e-10*max(1.,abs(est))
            assert abs(p*wp+q*wq+w) < 1e-12


def verify_literal_fourfold():
    """Enumerate all 4^4 outcomes per bin, including signed samples on the null."""
    states=list(product((-.08,.08), repeat=2))
    result={}
    for kind in ("H","KL"):
        for null in (True,False):
            pm, qm=.42,(.42 if null else .51)
            direct=np.zeros(3)
            signed_min=float("inf")
            for i,j,k,l in product(range(4), repeat=4):
                P=np.array([pm+states[h][0] for h in (i,j,k,l)])
                Q=np.array([qm+states[h][1] for h in (i,j,k,l)])
                values=np.zeros(3)
                for p,q in ((P,Q),(1-P,1-Q)):
                    d12=(p[0]-q[0])*(p[1]-q[1])
                    w,wp,wq=weights(kind,p[2],q[2])
                    mid=float(weights(kind,(p[2]+p[3])/2,(q[2]+q[3])/2)[0])
                    values+=d12*np.array([float(w),mid,float(w+wp*(p[3]-p[2])+wq*(q[3]-q[2]))])
                direct+=values/256
                signed_min=min(signed_min,values[0])
            assert signed_min < 0
            truth=sum((a-b)**2*weights(kind,a,b)[0] for a,b in ((pm,qm),(1-pm,1-qm)))
            assert direct[2] <= truth+1e-12 <= direct[1]+2e-12 <= direct[0]+3e-12
            if null: assert max(np.abs(direct)) < 1e-14
            result[f"{kind}_{'null' if null else 'signal'}"]=dict(exact=float(truth),
                mean_upper3=float(direct[0]),mean_upper4=float(direct[1]),
                mean_lower4=float(direct[2]),minimum_signed_sample=float(signed_min))
    return result


def run():
    calculus_selfcheck()
    return dict(benchmark=benchmark(), rare=rare_denominator(), shared=shared_parent(),
                literal_enumeration=verify_literal_fourfold(),
                path_enumeration=enumerate_periodic_chain(),
                one_plaquette_su2=[exact_su2(h) for h in (2.299188,6.,12.)])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=DEFAULT)
    args=parser.parse_args()
    report=run()
    args.output.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report["benchmark"],indent=2))
