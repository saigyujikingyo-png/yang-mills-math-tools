"""Integrate the signed fixed-anchor force and verify the formula on a finite gauge model."""

import argparse
import csv
import gzip
from itertools import product
import json
from math import atanh, fsum, sqrt
from pathlib import Path
from statistics import mean, stdev

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import t as student

if __package__:
    from .mixed_paired_fixed_anchor_probe_run import DATA, node_path, root_path
else:
    from mixed_paired_fixed_anchor_probe_run import DATA, node_path, root_path


METHODS = ["raw1", "rb1", "rb4", "rb8"]


def summarize(values):
    x = np.asarray(values, dtype=float)
    se = x.std(ddof=1) / np.sqrt(x.size)
    q1, q2 = student.ppf([.95, .975], x.size-1)
    return dict(n=x.size, mean=float(x.mean()), se=float(se),
                interval95=[float(x.mean()-q2*se), float(x.mean()+q2*se)],
                lower_one95=float(x.mean()-q1*se), upper_one95=float(x.mean()+q1*se))


def compare(a, b):
    a, b = np.asarray(a), np.asarray(b)
    va, vb = a.var(ddof=1)/len(a), b.var(ddof=1)/len(b)
    df = (va+vb)**2 / (va**2/(len(a)-1)+vb**2/(len(b)-1))
    point, se = a.mean()-b.mean(), np.sqrt(va+vb)
    width = student.ppf(.975,df)*se
    return dict(mean=float(point), se=float(se), df=float(df),
                interval95=[float(point-width),float(point+width)])


def sech(x):
    small = np.exp(-np.abs(x))
    return 2*small / (1+small**2)


def independent_readback(data):
    """Aggregate named CSV columns directly, without the primary array layout."""
    roots, nonlinear = [], []
    for i in range(24):
        parts = []
        for j in range(4):
            with gzip.open(node_path(data, i, j), "rt") as f:
                rows = list(csv.DictReader(f))
            assert len(rows) == 640
            terms = [(1 if row["swap"] == "1" else -1) * float(row["rb8"]) for row in rows]
            parts.append(fsum(terms)/640)
        roots.append(mean(parts))
        nonlinear.append(float(sech(roots[-1])) - stdev(parts)**2/(12*sqrt(6)))
    return dict(mu=mean(roots),se=stdev(roots)/sqrt(len(roots)),nonlinear=mean(nonlinear),
                nonlinear_se=stdev(nonlinear)/sqrt(len(roots)))


def statistics(data):
    params = np.zeros((24, 4))
    observations = np.zeros((24, 4, 2, 2, 160, 4))
    norm_error = 0.
    for i in range(24):
        anchors = np.fromfile(root_path(data, i), dtype="<f8").reshape(4, 12**3, 3, 4)
        norm_error = max(norm_error, float(np.max(np.abs(np.sum(anchors**2,axis=-1)-1))))
        for j in range(4):
            with gzip.open(node_path(data, i, j), "rt") as stream:
                assert stream.readline().strip() == "root,stratum,stream,swap,step,s,raw,rb1,rb4,rb8"
                a = np.loadtxt(stream, delimiter=",").reshape(2, 2, 160, 10)
            assert np.all(a[..., 0] == i) and np.all(a[..., 1] == j)
            assert np.all(a[..., 2] == np.arange(2)[:, None, None])
            assert np.all(a[..., 3] == np.arange(2)[None, :, None])
            assert np.all(a[..., 4] == np.arange(160)) and np.all(np.isfinite(a))
            params[i,j] = a[0,0,0,5]
            assert j <= 8 * params[i,j] < j+1 and np.all(a[...,5] == params[i,j])
            observations[i,j] = a[...,6:]
    assert norm_error < 1e-12 and len(set(params.ravel())) == params.size
    signed = (observations[:,:,:,1] - observations[:,:,:,0]) / 2
    by_stratum = signed.mean(axis=(2,3))
    roots = by_stratum.mean(axis=1)
    main = roots[:,-1]
    stats = {name:summarize(roots[:,k]) for k,name in enumerate(METHODS)}
    index = np.arange(24)
    inner = signed[...,3].mean(axis=(1,3))
    early = signed[:,:,:,:80,3].mean(axis=(1,2,3))
    late = signed[:,:,:,80:,3].mean(axis=(1,2,3))
    diagnostics = dict(
        inner_cold=summarize(inner[:,0]), inner_hot=summarize(inner[:,1]),
        inner_hot_minus_cold_paired=summarize(inner[:,1]-inner[:,0]),
        early=summarize(early), late=summarize(late), late_minus_early_paired=summarize(late-early),
        outside_hot_minus_cold=compare(main[index%2==1],main[index%2==0]),
        outside_long_minus_short_warm=compare(main[index%4>=2],main[index%4<2]),
        last_12_minus_first_12=compare(main[12:],main[:12]),
        methods_minus_primary={name:summarize(roots[:,k]-main)
                               for k,name in enumerate(METHODS[:-1])})
    stratum_summary = []
    for j in range(4):
        scores = observations[:,j,:,:,:,-1].mean(axis=(1,3))
        stratum_summary.append(dict(s_min=float(params[:,j].min()),
            s_max=float(params[:,j].max()), s_mean=float(params[:,j].mean()),
            native=summarize(scores[:,0]), exchanged=summarize(scores[:,1]),
            signed_contribution=summarize(by_stratum[:,j,3]/4)))
    sample_variance = np.var(by_stratum[:,:,3], axis=1, ddof=1)
    nonlinear = sech(main) - sample_variance/(12*np.sqrt(6))
    secondary = dict(raw_lower_estimator=summarize(nonlinear), raw_sech=summarize(sech(main)),
                     variance_penalty=summarize(sample_variance/(12*np.sqrt(6))),
                     by_root=nonlinear.tolist())
    threshold = {}
    for p in (.94636,.942305524):
        w = sqrt(1-p*p)
        threshold[str(p)] = w*atanh(w)
    upper = stats["rb8"]["upper_one95"]
    p_lower = None
    if upper >= 0:
        omega = brentq(lambda x: x*np.tanh(x)-upper, 0., upper+2)
        p_lower = float(sech(omega))
    root_record = [dict(root=i, s=params[i].tolist(),
                  signed_half_force_by_stratum=by_stratum[i,:,3].tolist(), mu=float(main[i]))
                  for i in range(24)]
    repeat = independent_readback(data)
    assert abs(repeat["mu"]-stats["rb8"]["mean"])<1e-11
    assert abs(repeat["se"]-stats["rb8"]["se"])<1e-11
    assert abs(repeat["nonlinear"]-secondary["raw_lower_estimator"]["mean"])<1e-11
    return dict(roots=24, strata_per_root=4, raw_rows=24*4*2*2*160, four_link_norm_error=norm_error,
        methods=stats, strata=stratum_summary, diagnostics=diagnostics, secondary=secondary,
        working_sharp_p_lower_from_one_sided_mu=p_lower, sharp_mu_thresholds=threshold,
        root_records=root_record, independent_named_csv=repeat)


def exact_gauge():
    """Two Z2 Wilson circles: one three-step arm with its complete four endpoint loops."""
    length, m, beta = 2, 6, atanh(.8)
    r = np.tanh(beta)**length
    spins = np.array(list(product((-1.,1.), repeat=4)))
    zweight, ulog, integrals = [], [], []

    def arm(s, endpoints):
        x0,x1,y0,y1=endpoints
        a,b,c,d=spins.T
        interior = (1+r*x0*a)*(1+r*x1*b)*(1+r*c*y0)*(1+r*d*y1)
        xi=np.stack((a*c,b*d,a*d,b*c))
        gam=np.array([1-s,1-s,s,s])*beta
        t=np.tanh(gam)
        f=1+t[:,None]**length * xi
        sign=np.array([-1,-1,1,1])
        fp=(sign*beta*length*t**(length-1)*(1-t*t))[:,None]*xi
        per_state=interior * np.prod(f,axis=0)
        value=per_state.mean()
        # The common cosh factors cancel between the two four-anchor orders.
        force=(per_state * np.sum(fp/f,axis=0)).mean()/value
        return value, force

    for z in spins:
        perm=z[[1,0,2,3]]
        a,b=arm(0,z)[0],arm(0,perm)[0]
        zweight.append(a*a)
        ulog.append(np.log(a/b))
        integrals.append(quad(lambda s: arm(s,perm)[1]-arm(s,z)[1],0,.5,
                              epsabs=2e-13)[0])
    nu=np.array(zweight)/np.sum(zweight)
    ulog=np.asarray(ulog)
    assert np.max(np.abs(np.asarray(integrals)-ulog))<5e-13
    actual_p=float(nu@sech(ulog))
    independent_p=float((1+r**(2*m))/(1+r**m)**2)
    assert abs(actual_p-independent_p)<1e-14
    mu=float(nu@ulog)
    assert mu>=np.sqrt(1-actual_p**2)*np.arctanh(np.sqrt(1-actual_p**2))-1e-14
    return dict(L=length, m=m, tanh_beta=.8, integral_mu=mu, direct_p=actual_p,
                max_per_anchor_integral_error=float(np.max(abs(np.asarray(integrals)-ulog))))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    result=dict(finite_gauge=exact_gauge(), actual_wilson=statistics(args.data))
    report=json.dumps(result,indent=2,allow_nan=False)+"\n"
    if args.output: args.output.write_text(report)
    else: print(report,end="")
