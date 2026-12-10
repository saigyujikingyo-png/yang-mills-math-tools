"""Whole-chain Gram matrices and protected two-direction normal-mode fits."""
import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import minimize_scalar
from scipy.stats import f as fisher, t as student
import sympy as sy

HERE = Path(__file__).resolve().parent
COEFF = np.array([1 / 256, -11 / 64, 1.0])
RADIUS = float(np.ceil(1e6 * np.sqrt(4 * 39 / 36 * fisher.isf(.010, 4, 36))) / 1e6)
T_LIMIT = float(np.ceil(1e6 * student.isf(.01 / 18, 39)) / 1e6)
PRIMITIVE_PAD = 1e-9

def chain_mean(x, words=False):
    return x.mean(axis=tuple(range(1, x.ndim - int(words))))

def grams(x):
    i, j = x[..., 0], x[..., 1]
    return np.stack([chain_mean(i*i), chain_mean(i*j), chain_mean(j*j)], axis=1)

def observations(side):
    with np.load(HERE / f"samples{side}.npz", allow_pickle=False) as archive:
        layers, inner, ids = (archive[k] for k in ("planes", "inner", "ids"))
    if np.unique(ids.reshape(-1, 2), axis=0).shape[0] != 40 * 32:
        raise ValueError("unexpected repeated parent field")
    walls = layers.sum(axis=4) / np.sqrt(side)
    raw0 = walls[..., :1]
    near = (inner[:, :, :, 0] + np.roll(inner[:, :, :, 1], 1, axis=2)) / 2
    lags = [chain_mean(raw0 * near, words=True)]
    for lag in range(2, 7):
        pairs = []
        for depth in (1, 2):
            blocks, end = divmod(depth + lag, 3)
            if blocks == 0 or end == 0:
                continue
            left = inner[:, :, :, depth - 1]
            right = np.roll(inner[:, :, :, end - 1], -blocks, axis=2)
            pairs.append(chain_mean((left[..., :1]*right + right[..., :1]*left)/2, words=True))
        lags.append(np.mean(pairs, axis=0))
    lags = np.stack(lags, axis=1)
    moment = lags[:, :, 0]
    source = np.stack([moment[:, 1], moment[:, 1:4] @ COEFF,
                       moment[:, 1:6] @ np.convolve(COEFF, COEFF)], axis=1)
    contact = np.stack([lags[:, 0], lags[:, 2] - 11 / 64 * lags[:, 1]], axis=2)
    return contact.reshape(40, 4), source, grams(walls), grams(layers)

def upper_lower(mu, widths):
    def mat(vec):
        return np.array([[vec[0], vec[1]], [vec[1], vec[2]]])
    envelope = np.diag(widths[[0, 2]] + widths[1])
    return mat(mu) + envelope, mat(mu) - envelope

def interval(obs, pad):
    mu = obs.mean(axis=0)
    widths = T_LIMIT * obs.std(axis=0, ddof=1) / np.sqrt(len(obs)) + pad
    return mu, widths

def operator(v):
    return np.kron(np.eye(2), np.array(v, ndmin=2))

def fit_radius(mu, cov, v):
    b = operator(v)
    x = b @ mu
    return np.sqrt(x @ np.linalg.solve(b @ cov @ b.T, x))

def nearest_singular(mu, cov):
    def distance(angle):
        return fit_radius(mu, cov, [np.sin(angle), np.cos(angle)])
    # The global lower bound below is checked over the entire projective line over Q.
    angles = np.linspace(-np.pi/2, np.pi/2, 1001)
    vals = [distance(a) for a in angles]
    candidates = [(vals[0], angles[0])]
    for j in range(1, len(angles)-1):
        if vals[j] <= min(vals[j-1], vals[j+1]):
            res = minimize_scalar(distance, bounds=(angles[j-1], angles[j+1]), method="bounded",
                                  options={"xatol":1e-15})
            candidates.append((res.fun, res.x))
    dist, angle = min(candidates)
    rat = sy.Rational
    c = sy.Matrix(cov).applyfunc(rat)
    z = sy.Matrix(mu).applyfunc(rat)
    t = sy.Symbol("t", real=True)
    b = sy.Matrix([[t, 1, 0, 0], [0, 0, t, 1]])
    m, v = b*c*b.T, b*z
    lo = np.floor(dist * 1e5) / 1e5
    p = sy.Poly((v.T*m.adjugate()*v)[0] - rat(str(lo))**2 * m.det(), t)
    assert p.degree() == 4 and p.LC() > 0 and p.count_roots(-sy.oo, sy.oo) == 0
    v0 = Fraction(float(np.tan(angle))).limit_denominator(10**7)
    br = b.subs(t, rat(v0.numerator, v0.denominator))
    brc = br*c*br.T
    dz = c*br.T*brc.inv()*br*z
    assert br*(z-dz) == sy.zeros(2, 1)
    d2 = (dz.T*c.inv()*dz)[0]
    hi = np.ceil(np.sqrt(float(d2))*1e5) / 1e5
    assert d2 < rat(str(hi))**2
    return {"radius_range":[lo, hi], "kernel_work_slope":str(v0),
            "kernel_original_slope":float(v0)-1/256,
            "rank_one_work_contact":np.array(z-dz, dtype=float).reshape(2,2).tolist(),
            "certified_ellipsoid_contains_rank_one":bool(d2 < rat(str(RADIUS))**2)}

def two_ends(norm2, sup, side, ell):
    k, r, z, y = ((8, .420, .898, .804) if side == 4 else (6, .256, .797, .699))
    def tail(n): return r**(n//k)*z**(n%k)
    return np.sqrt(4*y**(2*ell)*norm2 + 2*sup**2*(z**(2*ell)*tail(2*ell)+tail(4*ell)))

def rank_and_costs(side, ell, m, cov, means, widths, pads, singular):
    a, C, K = [upper_lower(x, y) for x,y in zip(means, widths)]
    v = side**3
    dmax = 2*np.sqrt(v)*np.ones(2)
    fsup = dmax * np.array([1, 1+11/64])
    # D shear words have range at most two per site, including u^2-lambda*u.
    dnorm = np.maximum(0, means[1][[0,2]]+widths[1][[0,2]])
    anorm = np.maximum(0, means[0][[0,2]]+widths[0][[0,2]])
    fnorm = np.array([anorm[0], (np.sqrt(anorm[1])+np.sqrt(anorm[0])/256)**2])
    dedge = two_ends(dnorm,dmax,side,ell)
    fedge = two_ends(fnorm,fsup,side,ell)
    pad = np.outer(dedge, fedge)+pads
    cp = C[0]
    cm = C[1] - np.eye(2)*np.dot(dedge, dedge)
    assert eigvalsh(cm)[0] > 0
    layout_ratio = float(eigvalsh(K[0], cm)[-1])*(1+1e-9)
    joint = RADIUS + max(np.sqrt((x @ np.linalg.solve(cov, x))) for signs in product([-1,1],repeat=4)
                         for x in [np.array(signs)*pad.reshape(4)])
    out = {}
    for name, vec, source_i in (("PM", [1,0],0), ("fstar",[1/256,1],1)):
        b = operator(vec)
        vmu = b @ m
        vcov = b @ cov @ b.T
        direction = np.linalg.solve(vcov, vmu)
        start = np.arctan2(direction[1], direction[0])
        def witness(angle):
            ray = np.array([np.cos(angle), np.sin(angle)])
            margin = max(0., ray @ vmu - RADIUS*np.sqrt(ray @ vcov @ ray)
                         - np.abs(ray) @ pad @ np.abs(vec))
            return margin**2 / (ray @ cp @ ray), margin, ray
        # Every ray is already inside the same four-coordinate and Gram event.
        angles = np.linspace(-np.pi, np.pi, 513)
        j = max(range(len(angles)), key=lambda n: witness(angles[n])[0])
        opt = minimize_scalar(lambda a: -witness(a)[0], method="bounded",
                              bounds=(angles[j] - .02, angles[j] + .02))
        chosen = max((start, opt.x),key=lambda a:witness(a)[0])
        _, _, ray = witness(chosen)
        direction = np.rint(ray*10**8)/10**8
        margin = max(0., direction @ vmu - RADIUS*np.sqrt(direction @ vcov @ direction)
                     - np.abs(direction) @ pad @ np.abs(vec))
        delta = margin**2 / ((direction@cp@direction)*anorm[source_i])*(1-1e-9)
        out[name] = {"work_response":vmu.tolist(),"cost_direction":direction.tolist(),
                     "signed_lower":margin,"source_upper":anorm[source_i],
                     "distance_to_zero":fit_radius(m,cov,vec),
                     "explained_lower":delta,"e_over_alpha_upper":np.sqrt(1-delta)}
    work_to_original = np.array([[1,-1/256],[0,1.]])
    min_sigma = np.sqrt(eigvalsh(cov)[0])*(1-1e-8)*max(0.,singular["radius_range"][0]-joint)
    all_gain = min_sigma**2/(eigvalsh(cp)[-1]*eigvalsh(work_to_original.T@a[0]@work_to_original)[-1])*(1-1e-8)
    return {"work_systematic":pad.tolist(),"effective_hotelling_radius":joint,
            "layout_cost_ratio_upper":layout_ratio, "directions":out,
            "all_explained_lower":all_gain,"all_e_over_alpha_upper":np.sqrt(1-all_gain),
            "reader_global_upper":cp.tolist(),"reader_global_lower":cm.tolist(),"cut_upper":K[0].tolist()}

def summarize(side):
    resp, source, C, K = observations(side)
    v=side**3
    k,r,z = (8,.420,.898) if side==4 else (6,.256,.797)
    def tail(n):return r**(n//k)*z**(n%k)
    circ = 4*v*(tail(282)+tail(288))
    primitive = PRIMITIVE_PAD+circ
    rowpad = np.array([[primitive,primitive*(1+11/64)]]*2)
    scalars = [interval(source, primitive*np.array([1,np.sum(abs(COEFF)),np.sum(abs(COEFF))**2])),
               interval(C, 2e-12+8*v*tail(288)),
               interval(K, 2e-12+8*side**2*tail(288))]
    means, widths = zip(*scalars)
    mu = resp.mean(axis=0)
    cov = np.cov(resp, rowvar=False)/40
    sing = nearest_singular(mu, cov)
    return {"response_work":mu.reshape(2,2).tolist(),"covariance_of_mean":cov.tolist(),
            "hotelling_radius":RADIUS, "student_factor":T_LIMIT,"circle_primitive":circ,
            "starts_cold_hot":[resp[::2].mean(axis=0).tolist(),resp[1::2].mean(axis=0).tolist()],
            "gram_means_A_global_cut":[x.tolist() for x in means],
            "gram_widths_A_global_cut":[x.tolist() for x in widths],
            "singular":sing,
            "ends":{str(n):rank_and_costs(side,n,mu,cov,means,widths,rowpad,sing) for n in (96,144)}}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--save",action="store_true")
    args=ap.parse_args()
    out={str(side):summarize(side) for side in (4,6)}
    if args.save:
        (HERE/"report.json").write_text(json.dumps(out,ensure_ascii=False,indent=2)+"\n")
    for side,box in out.items():
        print(side,"rank radius",box["singular"],"relative costs",box["ends"]["96"]["layout_cost_ratio_upper"])
        print(side,"PM/fstar",box["ends"]["96"]["directions"],"full",box["ends"]["96"]["all_explained_lower"])
    if not args.save:
        saved=json.loads((HERE/"report.json").read_text())
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for key in a:check(a[key],b[key])
            elif isinstance(a,str):assert a==b
            else: np.testing.assert_allclose(a,b,rtol=5e-8,atol=3e-25)
        check(out,saved)

if __name__=="__main__":main()
