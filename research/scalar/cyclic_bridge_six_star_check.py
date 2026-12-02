"""Independent finite-state star, C6 closure and high-precision raw archive checks."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import product
import json
from math import atan, pi, prod, sin, sqrt
from pathlib import Path


DATA = Path(__file__).with_name("cyclic_bridge_six_star_data")


def worst_overlap(p):
    return min(sum(p[i]*p[(i+d)%6]/(p[i]+p[(i+d)%6])
                   for i in range(6) if p[i]+p[(i+d)%6]) for d in (1,2,3,4,5))


def enumerate_star():
    # The target and hub weights are perfect squares, so one midpoint heat bath
    # and its two half-steps of work have exact rational densities/likelihoods.
    amplitude = ((7,1),(3,2),(2,1),(1,3),(1,2),(2,3))
    center = (2,3)
    kernels = []
    for h, a in enumerate(amplitude):
        mixing = F(h+2,10)
        mid = [y*z for y,z in zip(a,center)]
        kernels.append([[mixing*mid[v]/sum(mid)+(1-mixing)*(s==v)
                         for v in range(2)] for s in range(2)])
    totals = [sum(x*x for x in a) for a in amplitude]
    marginal = [F(0)]*6
    retained = [F(0)]*6
    for s in range(2):
        for z in product(range(2),repeat=6):
            ref = center[s]**2*prod(kernels[g][s][z[g]] for g in range(6))
            flow = [amplitude[h][z[h]]**2*kernels[h][z[h]][s]*
                    prod(kernels[g][s][z[g]] for g in range(6) if g!=h)
                    for h in range(6)]
            work_weight = [F(amplitude[h][s]*amplitude[h][z[h]],center[s]*center[z[h]])
                           for h in range(6)]
            assert all(ref*w==u for w,u in zip(work_weight,flow))
            posterior = [w/sum(work_weight) for w in work_weight]
            c = worst_overlap(posterior)
            for h in range(6):
                anchored = posterior[h:]+posterior[:h]
                assert worst_overlap(anchored)==c
                marginal[h] += sum(flow)*posterior[h]
                retained[h] += flow[h]*(1-c)
    assert marginal==totals
    p = [F(z,sum(totals)) for z in totals]
    measured = 1-sum(retained)/sum(totals)
    assert 0<measured<worst_overlap(p)

    # Four independent edge labels, recast as six fixed-total-seam circles.
    # The full circulant transfer is positive definite by diagonal dominance.
    assert totals[0]>sum(totals[1:]) and totals[1:]==totals[:0:-1]
    mass, survived = [0]*6, [F(0)]*6
    for steps in product(range(6),repeat=4):
        seam=sum(steps)%6
        mass[seam]+=prod(totals[g] for g in steps)
        survived[seam]+=prod(retained[g] for g in steps)
    assert sum(mass)==sum(totals)**4 and sum(survived)==sum(retained)**4
    assert mass[1:]==mass[:0:-1] and all(n<=mass[0] for n in mass)
    print("finite star E[c], c(E[v]), four-block loss",
          float(measured),float(worst_overlap(p)),float(1-sum(survived)/sum(mass)))


def t7_quantile():
    # Integrate the t7 density with t=sqrt(7)*cot(theta) and expand sin(theta)^6.
    low, high = 2.,8.
    for _ in range(60):
        t=(low+high)/2
        a=atan(sqrt(7)/t)
        tail=(10*a-7.5*sin(2*a)+1.5*sin(4*a)-sin(6*a)/6)/(10*pi)
        if tail>1/800:
            low=t
        else:
            high=t
    return D(str((low+high)/2))


def decimal_row(row):
    cs = []
    radii = [[],[],[]]
    cos = (2,1,-1,-2,-1,1)
    sin_unit = (0,1,1,0,-1,-1)
    for i in range(4):
        v=[D(row[f"w{i}_{g}"]).exp() for g in range(6)]
        p=[w/sum(v) for w in v]
        cs.append(worst_overlap(p))
        for ell in (1,2,3):
            a=sum(cos[ell*j%6]*p[j] for j in range(6))
            b=sum(sin_unit[ell*j%6]*p[j] for j in range(6))
            radii[ell-1].append((a*a+3*b*b).sqrt()/2)
    return [sum(cs)/4,1-prod(1-c for c in cs),*(1-prod(f) for f in radii),D(row["plaquette"])]


def check_archive():
    report=json.loads((DATA/"results.json").read_text(),parse_float=D)
    manifest=json.loads((DATA/"provenance.json").read_text())
    for filename, digest in manifest["source_sha256"].items():
        assert sha256((DATA.parents[1]/filename).read_bytes()).hexdigest()==digest
    largest, working_error = D(0), D(0)
    q=t7_quantile()
    outcomes={"product":[],"working":[]}
    for seam,part in enumerate(report["strata"]):
        means=[]
        for chain in range(8):
            path=DATA/f"seam{seam}_chain{chain}.csv.gz"
            assert sha256(path.read_bytes()).hexdigest()==part["raw_sha256"][path.name]
            with gzip.open(path,"rt") as stream:
                next(stream)
                rows=[decimal_row(row) for row in csv.DictReader(stream)]
            assert len(rows)==12
            mean=[sum(a)/len(a) for a in zip(*rows)]
            largest=max(largest,max(abs(u-v) for u,v in zip(mean,part["chains"][chain])))
            means.append(mean)
        pl,wl=[],[]
        for j,values in enumerate(list(zip(*means))[:5]):
            lo=(prod(values)/800)**(D(1)/8)
            avg=sum(values)/8
            sem=(sum((v-avg)**2 for v in values)/56).sqrt()
            student=avg-q*sem
            largest=max(largest,abs(lo-part["product"][j]))
            working_error=max(working_error,abs(student-part["student"][j]))
            pl.append(lo)
            wl.append(max(lo,student))
        outcomes["product"].append(pl)
        outcomes["working"].append(wl)
    for method,parts in outcomes.items():
        for j,values in enumerate(zip(*parts)):
            cand=[]
            for r1,r2,r3 in product((0,1),repeat=3):
                w=(1,2*r1,2*r2,r3)
                cand.append((sum(v*k for v,k in zip(values,w))/sum(w),(r1,r2,r3)))
            minimum,corner=min(cand)
            assert list(corner)==report[method+"_worst_r"][j]
            working_error=max(working_error,abs(minimum-report[method][j]))
    print("raw decimal and Markov maximum error",largest)
    print("independent Student quantile and worst-corner maximum error",working_error)
    assert largest<D("3e-15") and working_error<D("2e-14")


if __name__=="__main__":
    enumerate_star()
    with localcontext() as ctx:
        ctx.prec=75
        check_archive()
