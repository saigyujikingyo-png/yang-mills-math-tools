"""Independent decimal reconstruction and finite-transfer test for the equal-time experiment."""
import argparse
import csv
from decimal import Decimal as D, localcontext
import gzip
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import subprocess

import numpy as np
from scipy.special import stdtrit

HERE = Path(__file__).resolve().parent
DATA = HERE / "paired_survival_equal_third_data"
LABELS = ("ordinary", "axial", "diagonal")


def average(values):
    return sum(values)/len(values)


def variance(values):
    center = average(values)
    return sum((x-center)**2 for x in values)/(len(values)-1)


def check_files():
    frozen = json.loads((DATA/"provenance.json").read_text())
    for name, digest in frozen["source_sha256"].items():
        assert sha256((HERE.parent/name).read_bytes()).hexdigest() == digest
    for name, digest in frozen["old_archive_sha256"].items():
        assert sha256((HERE/"paired_survival_orbit_data"/name).read_bytes()).hexdigest() == digest


def roots(side, seam, chain, hashes):
    path = DATA / f"l{side}_{LABELS[seam]}_c{chain}.csv.gz"
    assert sha256(path.read_bytes()).hexdigest() == hashes[path.name]
    with gzip.open(path, "rt") as stream:
        header = stream.readline().split()[1:]
        info = dict(zip(header[::2], header[1::2]))
        n = 16 * side // 3
        count = 48 if side == 3 else 16
        expected = dict(side=side, N=n, chain=chain, seed=1406324731909+1847549*side+376127*chain+148917121*seam,
                        hot=chain%2, warm=(512 if side == 3 else 480)*(1+int(chain>=8)), records=count,
                        stride=12, stages=256 if side == 3 else 1024, stratum=seam,
                        early=side, late=7*side//3, middle=2*side//3)
        assert all(int(info[k]) == v for k, v in expected.items())
        expected_beta = D("2.299188" if side == 3 else "2.510363")
        assert abs(D(info["beta"])-expected_beta) < D("4e-16")
        values = []
        for index, row in enumerate(csv.DictReader(stream)):
            assert int(row["root"]) == index and 0 <= int(row["origin"]) < n
            l, r = int(row["label"]), int(row["right_label"])
            sx, sy, swap = (int(row[x]) for x in ("sx", "sy", "swap"))
            assert 0 <= l < 8 and 0 <= r < 8 and sx in (-1, 1) and sy in (-1, 1) and swap in (0, 1)
            dx = (r&1)+((r>>1)&1)-(l&1)-((l>>1)&1)
            dy = (r>>2)-(l>>2)
            if swap:
                dx, dy = dy, dx
            assert (sx*dx % 3, sy*dy % 3) == ((0, 0), (1, 0), (1, 1))[seam]
            deficits = []
            for cut, arm in product(("early", "late"), ("left", "right")):
                prefix = f"{cut}_{arm}_"
                aa, bb = D(row[prefix+"a"]), D(row[prefix+"b"])
                assert 0 <= aa <= 1 and 0 <= bb <= 1
                d = 1-(1-aa)*(1-bb)
                assert abs(d-2*D(row[prefix+"loss"])) < D("5e-16")
                deficits.append(d)
            e, f, left, right = deficits
            values.append((left*right, 4-(2-e)*(2-f), D(row["plaquette"])))
    assert len(values) == count
    return values


def least_mixture(column):
    # The smallest tilted unnormalized expectation over all seam partition ratios
    # locates the infimum, without enumeration of corners of the ratio square.
    low, high = D(0), D(3)
    for _ in range(190):
        mid = (low+high)/2
        support = 3*(column[0]-mid)+8*min(0,column[1]-mid)+5*min(0,column[2]-mid)
        if support >= 0:
            low = mid
        else:
            high = mid
    return low


def compute():
    errors = []
    summaries = []
    q = D(1)/480
    tcrit = D(str(-stdtrit(15, float(q))))
    ref = json.loads((DATA/"results.json").read_text(), parse_float=D)
    for item in ref:
        side = item["side"]
        bounds = {"product": [], "working": []}
        for seam, part in enumerate(item["strata"]):
            tables = [roots(side, seam, i, part["raw_sha256"]) for i in range(16)]
            chains = [[average(col) for col in zip(*table)] for table in tables]
            for actual, archived in zip(chains, part["whole_chain_means"]):
                errors.extend(abs(a-b) for a,b in zip(actual,archived))
            for j, col in enumerate(zip(*chains)):
                mu, se = average(col), variance(col).sqrt()/4
                errors.extend((abs(mu-part["mean"][j]), abs(se-part["chain_se"][j])))
                for key, first, last in (("hot_minus_cold", col[1::2], col[::2]),
                                         ("long_minus_short_warmup", col[8:], col[:8])):
                    deltas = part["diagnostics"][key]
                    errors.extend((abs(average(first)-average(last)-deltas["mean"][j]),
                                   abs(((variance(first)+variance(last))/8).sqrt()-deltas["se"][j])))
                halves = []
                for table in tables:
                    vals = [row[j] for row in table]
                    halves.append(average(vals[len(vals)//2:])-average(vals[:len(vals)//2]))
                deltas = part["diagnostics"]["second_minus_first_half"]
                errors.extend((abs(average(halves)-deltas["mean"][j]),
                               abs(variance(halves).sqrt()/4-deltas["se"][j])))
                if j < 2:
                    exact = (q*prod(col))**(D(1)/16)
                    student = max(0,mu-tcrit*se)
                    working = max(exact,student)
                    errors.extend((abs(exact-part["product_lower"][j]), abs(student-part["student_lower"][j]),
                                   abs(working-part["working_lower"][j])))
                    if j == 0:
                        bounds["product"].append([])
                        bounds["working"].append([])
                    bounds["product"][-1].append(exact)
                    bounds["working"][-1].append(working)
        groups = {}
        for family, lowers in bounds.items():
            for only in (False, True):
                suffix = ("ordinary_only_" if only else "")+family
                local = [lowers[0], [0,0], [0,0]] if only else lowers
                z,b = (least_mixture(col) for col in zip(*local))
                h1 = (4-b)/4
                h2 = (4-b)/4-b*b/(48*(4-b))
                base = 3*z*z/(64*h1*(2-z.sqrt())**2)
                corrected = z*z*(4-z)/(64*h2*(2-z.sqrt())**2)
                requested = {"late_z_lower":z, "early_B_lower":b, "h1_upper":h1, "h2_upper":h2,
                             "baseline_third_loss_lower":base, "third_relative_loss_lower":corrected}
                errors.extend(abs(v-item[suffix][k]) for k,v in requested.items())
                groups[suffix] = {k:float(v) for k,v in requested.items()}
        summaries.append(dict(side=side, **groups))
    assert max(errors) < D("1e-13")
    return summaries, float(max(errors))


def transfer(diagonal):
    from numpy.linalg import matrix_power as power
    # 3 x 3 spatial orbit with two internal states. All transfer entries are
    # positive, all nine translations commute with the symmetric transfer.
    coordinates = list(product(range(3),range(3),range(2)))
    def unit(dx,dy):
        perm = [coordinates.index(((x+dx)%3,(y+dy)%3,h)) for x,y,h in coordinates]
        return np.eye(18)[:,perm]
    group = [unit(a,b) for a,b in product(range(3),repeat=2)]
    offsets = [(i+j,k) for i,j,k in product(range(2),repeat=3)]
    src = np.stack([unit(a,b) for a,b in offsets])
    signs = np.array([(-1)**(a+b) for a,b in offsets])
    rng = np.random.default_rng(731274)
    seed = rng.uniform(.01,.4,(18,18))
    kernel = diagonal*np.eye(18)+sum(g@seed@g.T for g in group)/9
    tmat = kernel@kernel.T
    tmat /= np.linalg.eigvalsh(tmat)[-1]
    def pieces(width):
        paths = power(tmat,width)@src
        s = paths.mean(0)
        d = np.einsum("i,ixy->xy", signs, paths)/8
        # One reversible exact-ratio sign-changing proposal at fixed endpoints.
        means = np.array([np.minimum(1,paths[signs!=signs[i]]/paths[i]).mean(0) for i in range(8)])
        defect = paths*(1-(1-means)**2)
        return s,d,defect.mean(0)
    def pair(left,right,width):
        return float(np.sum(left*(power(tmat,16-2*width)@right)))
    f = pieces(1)[0]
    w = pair(f,f,1)
    masses = [1.]
    for width in (3,5,7):
        s,d,eff = pieces(width)
        c = power(tmat,2)@f
        nxt = (c+d*d/c)/2
        masses.append(pair(nxt,nxt,width)/w)
        if width == 3:
            b = (4*pair(eff,s,width)-pair(eff,eff,width))/w
        if width == 7:
            a = pair(eff,eff,width)/w
            exact_z = pair(s-d*d/s,s-d*d/s,width)/w
            c2, y = c/s, (d/s)**2
            inactive = 1-y
            for ref in range(18):
                mass = np.outer(c2[:,ref],c2[:,ref])
                p = (1-y[:,ref]/c2[:,ref]**2)/2
                exact = mass*(1-np.outer(1-p,1-p))
                z = np.outer(inactive[:,ref],inactive[:,ref])
                g = z*z*(2+np.sqrt(z))/(64*(2-np.sqrt(z)))
                assert (exact >= g-2e-14).all()
        f = nxt
    assert 0 < a <= exact_z <= 1+1e-13
    denominator = 1-b/4-b*b/(48*(4-b))
    bound = a*a*(2+np.sqrt(a))/(64*denominator*(2-np.sqrt(a)))
    observed = 1-masses[3]/masses[2]
    assert masses[2] <= denominator and bound <= observed
    return dict(diagonal=diagonal,h=masses,exact_third_loss=observed,late_exact_z=exact_z,
                late_finite_kernel_a=a,early_b=b,h2_upper=denominator,third_lower=bound)


def replay(binary):
    rows = []
    for side, seam, chain in ((3,0,0),(3,1,11),(6,0,6),(6,2,13)):
        warm = (512 if side==3 else 480)*(1+(chain>=8))
        args = (side,chain,warm,1,12,256 if side==3 else 1024,seam)
        fresh = subprocess.check_output([binary,"run",*map(str,args)]).splitlines()
        path = DATA/f"l{side}_{LABELS[seam]}_c{chain}.csv.gz"
        original = gzip.decompress(path.read_bytes()).splitlines()
        assert fresh[1:] == original[1:3]
        rows.append(dict(side=side, stratum=LABELS[seam], chain=chain, first_root_byte_identical=True))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default="/tmp/ym-equal-third-20261202")
    args = parser.parse_args()
    check_files()
    with localcontext() as ctx:
        ctx.prec = 64
        result, error = compute()
    report = dict(independent_decimal_reconstruction=result, maximum_absolute_difference=error,
                  exact_transfer_checks=[transfer(d) for d in (3, 30, 300)], first_root_replays=replay(args.binary))
    (DATA/"independent.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(error, report["exact_transfer_checks"], report["first_root_replays"])
