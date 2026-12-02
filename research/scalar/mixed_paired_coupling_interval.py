"""Wilson bare-coupling intervals from positive partitions and archived endpoint plaquettes."""
import json
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t as student

from scalar.mixed_deep_circle_calibration import read as read_axis
from scalar.mixed_paired_character_cost import packed_purity_at_ratio, packed_ratio
from scalar.mixed_paired_sewn import read as read_sewn


ROOT = Path(__file__).resolve().parent
NFACE = 6*6**3*10
BETA = 2.510363
CENTER = .65
WIDTHS = (.0025, .01)
TAIL = (.05-.025-.05/32)/8
FLOOR, CEIL = .174, .830
SQRT3_THRESHOLD = 2**(-10/3)


def source_limits():
    joint = json.loads((ROOT/"mixed_odd_deeper_slice_data/joint-bounds.json").read_text())
    sewn = json.loads((ROOT/"mixed_paired_sewn_data/combined.json").read_text())
    return np.array([log(joint["by_period"]["10"]["partition"]["box"][0][0]),
                     sewn["log_purity_t95"][0]])


def geometry(n, shift):
    lengths = (6,6,6,n)
    sites = list(product(*(range(d) for d in lengths)))
    def forward(s, axis):
        dest = list(s)
        dest[axis] = (dest[axis]+1)%lengths[axis]
        if axis == 3 and dest[3] == 0:
            dest[0] = (dest[0]+shift)%6
        return tuple(dest)
    tree = {(s,i) for s in sites for i in range(4)
            if not any(s[:i]) and s[i]+1 < lengths[i]}
    incident = {(s,i):set() for s in sites for i in range(4)}
    opposite = {e:[] for e in incident}
    hist = [0]*5
    for s in sites:
        for i,j in combinations(range(4),2):
            ea, eb = (s,i), (forward(s,j),i)
            ec, ed = (s,j), (forward(s,i),j)
            edges = (ea,eb,ec,ed)
            for a,b in ((ea,eb),(eb,ea),(ec,ed),(ed,ec)):
                incident[a].add((s,i,j))
                opposite[a].append(b)
            hist[sum(e not in tree for e in edges)] += 1
    assert len(tree) == len(sites)-1
    assert hist[0] == 0 and sum(k*m for k,m in enumerate(hist)) == 3*sum(hist)+6
    for links in opposite.values():
        assert len(set(links)) == 6
        assert all(incident[e].isdisjoint(incident[f]) for e,f in combinations(links,2))
    return hist


def bessel_series(z, order):
    # I_m(z)/(z/2)^m. For all terms after k the ratios decrease monotonically.
    term = F(1) if order == 1 else F(1,2)
    total = term
    lam = z*z/4
    for k in range(1, 51):
        term *= lam/(k*(k+order))
        total += term
    ratio = lam/(51*(51+order))
    return total, total+term*ratio/(1-ratio)


def mean_ratio(z):
    a, b = bessel_series(z, 1), bessel_series(z, 2)
    return z*b[0]/(2*a[1]), z*b[1]/(2*a[0])


def elementary_constants():
    lower_beta, upper_beta = F(2509363,10**6), F(2511363,10**6)
    rlo, rhi = mean_ratio(F(11))
    _, ahi = mean_ratio(6*upper_beta)
    # exp(7.14158) < B(11): rational Taylor upper with a decreasing tail.
    v = F(714158,100000)
    term, total = F(1), F(1)
    for k in range(1, 70):
        term *= v/k
        total += term
    assert total+term*v/70/(1-v/71) < bessel_series(F(11),1)[0]
    floor = rlo**3*(1-F(6,NFACE)*(1-rlo))-(F(1,2)+F(1,NFACE))*(11*rhi-v)/lower_beta
    ceil_sq = ahi**2*(1+5*ahi**2)/6
    assert floor > F(174,1000) and ceil_sq < F(830,1000)**2
    return float(floor), sqrt(float(ceil_sq))


def deficit(t, start, speed, curvature):
    # Integrate F' <= min(speed,sqrt(2*curvature*F)), using dimensionless t=D|delta beta|.
    initial = sqrt(2*curvature*start)
    if initial >= speed:
        return start+speed*t
    hit = (speed-initial)/curvature
    if t <= hit:
        return (sqrt(start)+sqrt(curvature/2)*t)**2
    return speed**2/(2*curvature)+speed*(t-hit)


def log_limits(t, method):
    lx, lp = source_limits()
    if method == "raw":
        return np.array([lx-2*t,lp-4*t])
    if method == "mean_positive":
        return np.array([lx-t,lp-2*t])
    if method == "glaeser":
        span, curv = 1., 1.
    else:
        assert method == "local"
        span, curv = CEIL-FLOOR, 1-FLOOR**2
    return -np.array([deficit(t,-lx,span,curv), deficit(t,-lp,2*span,2*curv)])


def thermal_result(bounds):
    x, purity = np.exp(bounds)
    cap = F(str((1-x)/12))
    _, upper = packed_ratio(cap, F(str(purity)))
    ratio = float(upper)
    return dict(x=float(x), purity=float(purity), ratio=ratio, energy=-log(ratio)/10,
                block_factor=2*ratio**.3, first_conflict=max(0., (1-sqrt(27*ratio/8))/2))


def threshold(method, target):
    def margin(t):
        lx, lp = log_limits(t,method)
        cap = F(str((1-exp(lx))/12))
        return exp(lp)-float(packed_purity_at_ratio(cap,F(str(target))))
    return brentq(margin, 0, 8, xtol=1e-14)/NFACE


def summarize(rows, tail=TAIL):
    m, n = rows.shape
    groups = rows.mean(axis=1)
    errors = [groups.std(ddof=1)/sqrt(m)]
    for width in (512,1024,2048):
        length = width//4
        count = n//length
        blocks = rows[:,:length*count].reshape(m,count,length).mean(axis=2)
        errors.append(sqrt(blocks.var(axis=1,ddof=1).mean()/(m*count)))
    se = float(max(errors))
    mean = float(groups.mean())
    delta = student.isf(tail,m-1)*se
    return dict(mean=mean, se=se, lo=mean-delta, hi=mean+delta,
                batches=[float(v.mean()) for v in (rows[:m//2],rows[m//2:])],
                half_difference=float((rows[:,n//2:]-rows[:,:n//2]).mean()))


def endpoint_scan():
    old, sewn = [], []
    for batch in (0,1):
        for chain in range(4):
            old.append(read_axis(10,batch,0,chain)["plaquette"])
            sewn.append(read_sewn("ab"[batch],chain)["plaquette"])
    old, sewn = np.stack(old), np.stack(sewn)
    assert old.shape == sewn.shape == (8,1024,2)
    plain, shifted = [NFACE*(s-CENTER) for s in (old[:,:,0],old[:,:,1])]
    long = 2*NFACE*(sewn[:,:,1]-CENTER)
    moments = [summarize(q) for q in (shifted,long)]
    # Guard the population readout against 9 or 12 significant digit ASCII storage.
    rounding = [NFACE*1e-8, 2*NFACE*1e-11]
    for item, margin in zip(moments,rounding):
        item["lo"] -= margin
        item["hi"] += margin
    lx, lp = source_limits()
    resulted = {}
    for width in WIDTHS:
        side = {}
        for sign in (-1,1):
            h = sign*width
            weights = np.exp(h*plain)
            data = summarize(weights)
            data["hi"] *= exp(width*rounding[0])
            data["ess_fraction"] = float(weights.mean()**2/(weights**2).mean())
            data["max_weight_fraction"] = float(weights.max()/weights.sum())
            data["positive_exp_max_inside_batch"] = [
                float(v.max()/v.sum()) for v in (weights[:4],weights[4:])]
            numerator = [h*m["lo" if h > 0 else "hi"] for m in moments]
            denominator = log(data["hi"])
            bounds = np.array([lx+min(0.,numerator[0]-denominator),
                               lp+min(0.,numerator[1]-2*denominator)])
            side[sign] = dict(mgf=data,log_limits=bounds.tolist(),**thermal_result(bounds))
        combined = np.minimum(side[-1]["log_limits"],side[1]["log_limits"])
        resulted[width] = dict(whole=thermal_result(combined),sides=side)
    return moments,resulted


def interpolated_limits(radius,moments,scan):
    sizes = np.array((0.,*WIDTHS))
    assert 0 <= radius <= sizes[-1]
    bounds = source_limits()
    for sign in (-1,1):
        upper = [0.]+[log(scan[w]["sides"][sign]["mgf"]["hi"]) for w in WIDTHS]
        for distance in set([radius,*[w for w in WIDTHS if w < radius]]):
            psi = np.interp(distance,sizes,upper)
            adj = [sign*distance*m["lo" if sign>0 else "hi"]-k*psi
                   for k,m in enumerate(moments,1)]
            bounds = np.minimum(bounds,source_limits()+adj)
    return bounds


if __name__ == "__main__":
    print("opposite-link checks and tree plaquettes",
          [(n,s,geometry(n,s)) for n,s in ((10,0),(10,2),(20,0))])
    print("independent SU(2) derivative constants",elementary_constants())
    print("method, positive-energy half width, width for three-step contraction")
    for name in ("raw","mean_positive","glaeser","local"):
        print(name,*[threshold(name,q) for q in (1.,SQRT3_THRESHOLD)])
    for width in (.000006,.000060,.000071,.000075):
        print("deterministic width",width,thermal_result(log_limits(NFACE*width,"local")))
    moments, rows = endpoint_scan()
    print(json.dumps(dict(tail=TAIL, shifted_and_20_step_means=moments, widths=rows),indent=2))
    def margin(h):
        lx,lp = interpolated_limits(h,moments,rows)
        return exp(lp)-float(packed_purity_at_ratio(F(str((1-exp(lx))/12)),F(str(SQRT3_THRESHOLD))))
    print("three-step certified empirical half width",brentq(margin,*WIDTHS))
    print("one reported scale-setting standard error, refined",
          thermal_result(interpolated_limits(.000071,moments,rows)))
    r = rows[.01]["whole"]["ratio"]
    print("five-step at widest interval: first-conflict lower, geometric factor",
          (1-sqrt(27/8)*r**.7)/2, 2*sqrt(r))
