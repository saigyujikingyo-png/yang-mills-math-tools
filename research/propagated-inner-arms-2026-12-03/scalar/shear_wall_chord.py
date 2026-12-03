"""Directed Hellinger certificate and a finite-bank spatial transport diagnostic."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from pathlib import Path
from statistics import mean, stdev
import argparse
import gzip
import hashlib
import json

import numpy as np
from scipy.stats import t as student
import sympy as sy

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "math_tools/handoffs/2026-12-03/wall-chord"
SC = ROOT / "scalar"
PREFIX = "mixed_paired_spatial_resumed_"


def quadrant(poly, s, t, both_high):
    """Map s to 1+u, t to 1+v or 1/(1+v), clearing positive factors."""
    d = sy.Poly(poly, s, t, domain=sy.ZZ)
    n, m = d.degree_list()
    a = [[0]*(m+1) for _ in range(n+1)]
    for (i, j), coeff in d.terms():
        b = j if both_high else m-j
        for k in range(i+1):
            for l in range(b+1):
                a[k][l] += int(coeff)*comb(i,k)*comb(b,l)

    def left(rows):
        # (2+u)^n times the polynomial at u/(2+u).
        N = len(rows)-1
        return [[sum(rows[i][j]*comb(N-i,k-i)*2**(N-k) for i in range(k+1))
                 for j in range(len(rows[0]))] for k in range(N+1)]

    def prove(rows, depth):
        if min(map(min,rows)) >= 0:
            return 1, depth
        assert depth < 20
        trans = list(zip(*rows))
        # The second half is the reciprocal polynomial on [0,1].
        a0, a1 = prove(left(trans),depth+1), prove(left(trans[::-1]),depth+1)
        return a0[0]+a1[0], max(a0[1],a1[1])

    return dict(degrees=[n,m], leaves_and_depth=prove(a,0))


def proof():
    s,t = sy.symbols("s t")
    p = 20*s**3-32*s**2+58*s-5
    h = (s-1)**2
    f = h*(1+40*(s*s-s+2)/p)
    for r in [p, p-20*(s*s-s+2), s*s-s+2]:
        assert min(sy.Poly(r.subs(s,s+1),s).all_coeffs()) >= 0
    certificates = {}
    for key, other in [("high_high",f),("high_low",h)]:
        gap = 3*(s-t)**2-s**2*(other.subs(s,t)-f-sy.diff(f,s)*(t*t-s*s)/(2*s))
        if other == f:
            gap /= (s-t)**2
        den = p**2*(p.subs(s,t) if other==f else 1)
        certificates[key] = quadrant(sy.cancel(den*gap),s,t,other==f)
    return certificates


def witness():
    """Rational P,Q with a single active branch, followed by a geometric tail."""
    n = 200
    live, end, cost = F(1), F(0), F(0)
    for i in range(2*n):
        s, r = 1+F(i,n), 1+F(i+1,n)
        t = 1-F(1,100000) if not i else 1-(s-1)**2/4
        p = (s*s-t*t)/(r*r-t*t)
        assert 0<t<s<r and 0<p<1
        end += live*(1-p)*(1-t)**2
        cost += live*(p*(1-r/s)**2+(1-p)*(1-t/s)**2)
        live *= p
    a,b,N = F(401,400),F(1,10**10),4800
    p = (1-b*b)/(a*a-b*b)
    def geom(x):
        return (1-x**N)/(1-x)
    cost += live*(p*(a-1)**2+(1-p)*(1-b)**2)*geom(p)
    end += live*((1-p)*(geom(p)-6*b*geom(p*a)+9*b*b*geom(p*a*a))
                 + p**N*(1-3*a**N)**2)
    assert 3*cost >= end > F(59,20)*cost > 0
    return dict(steps=2*n+N, ratio=round(float(end/cost),10),
                strict_lower="59/20")


def tables():
    d,r = [json.loads((SC/(PREFIX+k+".json")).read_text()) for k in ("discrimination","remainder")]
    hashes = d["raw_hash_by_old_extra_coupled_folder"]
    assert hashes == r["original_input_sha256"]
    vals = []
    assert len(d["roots"])==len(r["roots"])==24
    for i,(x,y) in enumerate(zip(d["roots"],r["roots"])):
        assert x["root"]==y["root"]==i and x["rank"]==y["rank"]
        a,b = [z["fine"]["full"]["coupled_weight_2"] for z in (x,y)]
        assert all(abs(u/2-v)<1e-15 for u,v in zip(a["M2_upper"],a["linear"]))
        vals.append(mean(a["linear"])+mean(b["residual_upper"]))
    c = (1-sqrt(.94636))/3457
    u = mean(vals)+student.ppf(.95,23)*stdev(vals)/sqrt(24)
    assert abs(u-.0001644728700850)<1e-15
    return d,dict(roots=len(vals), budget=round(c,16), mean=round(mean(vals),16),
                  exploratory_upper=round(float(u),16), times_budget=round(float(u/c),8))


def quantize(row):
    # Use exact decimal strings. The norm test uses the far corner of the fine cell.
    assert len(row)==4 and all(len(a)<48 for a in row)
    y = [int((Decimal(a)*1024).__floor__()) for a in row]
    assert sum(max(abs(u),abs(u+1))**2 for u in y) <= (14*1024)**2
    return [u//256 for u in y]


def raw_cells(d):
    folders = d["raw_hash_by_old_extra_coupled_folder"]
    out = np.zeros((24,2,2,8,1024,4), dtype=np.int8)
    with localcontext() as ctx:
        ctx.prec=64
        for folder,sha in sorted(folders.items(), key=lambda kv: kv[0]!="mixed_paired_spatial_affinity_data"):
            digest = hashlib.sha256()
            for i,root in enumerate(d["roots"]):
                raw = (SC/folder/f"root{i:02d}.csv.gz").read_bytes()
                digest.update(raw)
                rows = gzip.decompress(raw).decode().splitlines()[1:]
                assert len(rows)==8192
                for j,line in enumerate(rows):
                    row = line.split(",")
                    assert [int(x) for x in row[:2]]==[i,root["rank"]]
                    site,axis=map(int,row[2:4])
                    if not j and folder=="mixed_paired_spatial_affinity_data":
                        root["address"]=(site,axis)
                    assert (site,axis)==root["address"]
                    if "coupled" in folder:
                        y,k,l = map(int,row[4:7])
                        assert 0<=y<2 and 0<=k<4 and 0<=l<1024
                        assert j==(y*4+k)*1024+l and len(row)==15
                        for x in range(2):
                            out[i,y,x,4+k,l]=quantize(row[7+4*x:11+4*x])
                    else:
                        y,x,k,l = map(int,row[4:8])
                        offset = 2 if "clone" in folder else 0
                        assert 0<=y<2 and 0<=x<2 and offset<=k<offset+2 and 0<=l<1024
                        assert j==((y*2+x)*2+k-offset)*1024+l and len(row)==12
                        out[i,y,x,k,l]=quantize(row[8:])
            assert digest.hexdigest()==sha
    return out


def transport(a):
    # Encode four independent integer bins in base 128. No carry is possible.
    place = np.array([1,128,128**2,128**3],dtype=np.int64)
    assert np.max(np.abs(a.astype(np.int16)))<=56
    ids = (a.astype(np.int64)+60)@place
    moves = np.array(list(product((-1,0,1),repeat=4)))@place
    weights = np.repeat([1]*4+[2]*4,1024)
    missing = []
    for pair in ids.reshape(-1,2,8192):
        sides = []
        for x,y in (pair,pair[::-1]):
            covered = np.zeros(len(x),dtype=bool)
            lookup = set(y.tolist())
            for step in moves.tolist():
                covered |= np.fromiter((v in lookup for v in (x+step).tolist()),bool,len(x))
            sides.append(int(weights@(~covered)))
        missing.append(sides)
    per = F(3,3+8*18*31*16)
    lower = per*F(sum(map(max,missing)),48*sum(map(int,weights)))
    weakest = per*F(min(map(max,missing)),sum(map(int,weights)))
    # Compare against the irrational budget by rational squaring.
    for v,k in [(weakest,F("2.57")),(lower,F("3.8127"))]:
        assert 0 < 1-3457*v/k and (1-3457*v/k)**2 < F(".94636")
    return dict(missing_units=missing, units_each=12288, per=str(per),
                weakest_floor=str(weakest), empirical_floor=str(lower),
                decimal=round(float(lower),12))


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--raw",action="store_true")
    ap.add_argument("--build",action="store_true")
    args=ap.parse_args()
    data,study=tables()
    name=DATA/"cells.gz"
    if args.build:
        with name.open("xb") as out:
            out.write(gzip.compress(raw_cells(data).tobytes(),mtime=0))
    a=np.frombuffer(gzip.decompress(name.read_bytes()),np.int8).reshape(24,2,2,8,1024,4)
    if args.raw:
        assert np.array_equal(a,raw_cells(data))
    print(json.dumps(dict(chain=proof(),example=witness(),archive=study,
                          transport=transport(a)),indent=2))


if __name__=="__main__":
    main()
