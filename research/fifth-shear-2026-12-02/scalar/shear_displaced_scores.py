"""Extract the 57 measured pairs and evaluate two time-reflection sectors on separate chains."""
import argparse
import csv
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .shear_displaced_cert import SITES, ZERO, geometry, odd_placements, offset


HERE = Path(__file__).resolve().parent
DATA = HERE.parent/"math_tools"/"handoffs"/"2026-12-02"/"spatial57-return"


def load(path, default_lags=(0,3)):
    record = json.loads(path.read_text())
    lags = record.get("lags",default_lags)
    arrays = np.asarray([r["C"] for r in record["records"]], dtype=float)
    if arrays.shape != (len(record["records"]),len(lags),4,4,4):
        raise ValueError("invalid spatial or temporal layout")
    return dict(zip(lags,arrays.transpose(1,0,2,3,4))), record["frames"]


def column(a,w):
    return a[(slice(None),*w)]


def pair_scores(data, csv_path=None):
    c0,c3 = data[0],data[3]
    selected,_ = geometry()
    rows, terms = [],[]
    for z,w in sorted(selected.items()):
        plus,minus = offset(w,z),offset(w,z,-1)
        samples = [column(c0,ZERO),column(c0,z),column(c3,w),column(c3,plus),column(c3,minus)]
        a = 2*samples[2]-samples[3]-samples[4]
        b = samples[0]-samples[1]
        ruler = (2154 if w==ZERO else 153)/10**7
        correction = ruler*a-ruler**2*b
        terms.append(correction)
        row = dict(zip(("zx","zy","zz","wx","wy","wz"),(*z,*w)))
        for label,values in zip(("C0_origin","C0_z","C3_w","C3_w_plus_z","C3_w_minus_z",
                                 "linear","quadratic","score"),(*samples,a,b,correction)):
            row[label] = float(values.mean())
            row[label+"_chain_se"] = float(values.std(ddof=1)/np.sqrt(len(values)))
        row["ruler_over_1e7"] = round(ruler*10**7)
        rows.append(row)
    if csv_path:
        with csv_path.open("w",newline="") as stream:
            writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    return np.sum(terms,axis=0)


def odd_terms(data, external):
    # Translation, swap of the two real insertions, and bond-centered time reflection.
    def even_part(grid):
        neg = [0,3,2,1]
        return (grid+grid[:,neg][:,:,neg][:,:,:,neg])/2
    cross = even_part(data[2]-data[4])
    cov = even_part(data[0]-data[2])
    a = np.zeros(len(cross))
    b = np.zeros(len(cross))
    for z,sites in external.items():
        # Each allowed site receives the same weight in the average for this z.
        a += sum(column(cross,w)+column(cross,offset(w,z,-1)) for w in sites)/len(sites)
        b += sum(column(cov,offset(w,u,-1)) for w in sites for u in sites)/len(sites)**2
    return a,b


def odd_grids(data):
    def symmetric(grid):
        perms = [grid.transpose(0,*(1+i for i in p)) for p in permutations(range(3))]
        avg = np.mean(perms,axis=0)
        neg = [0,3,2,1]
        return ((avg+avg[:,neg][:,:,neg][:,:,:,neg])/2).reshape(len(grid),64)
    return symmetric(data[2]-data[4]), symmetric(data[0]-data[2])


def odd_ruler_coefficients(training, external):
    # The integer columns multiply C2-C4 and C0-C2 after spatial symmetrization.
    train_cross,train_cov = (s.mean(axis=0) for s in odd_grids(training))
    index = {site:i for i,site in enumerate(SITES)}
    linear = np.zeros(64,dtype=np.int64)
    quadratic = np.zeros(64,dtype=np.int64)
    directions = []
    smallest = float("inf")
    for z,sites in external.items():
        indices = [index[w] for w in sites]
        shifted = [index[offset(w,z,-1)] for w in sites]
        differences = np.array([[index[offset(w,u,-1)] for u in sites] for w in sites])
        gram = train_cov[differences]
        smallest = min(smallest,float(np.linalg.eigvalsh(gram)[0]))
        if smallest<=0:
            raise ArithmeticError("training covariance is not positive definite")
        a = train_cross[indices]+train_cross[shifted]
        ticks = np.rint(10**7*np.linalg.solve(2*gram,a)).astype(np.int64)
        directions.append([list(z),ticks.tolist()])
        np.add.at(linear,indices,ticks)
        np.add.at(linear,shifted,ticks)
        np.add.at(quadratic,differences.ravel(),-(ticks[:,None]*ticks).ravel())
    fingerprint = sha256(json.dumps(directions,separators=(",",":")).encode()).hexdigest()
    return linear,quadratic,smallest,fingerprint


def working(series, family=3):
    n = len(series)
    mean = float(series.mean())
    se = float(series.std(ddof=1)/np.sqrt(n))
    critical = float(student.ppf(1-.05/family,n-1))
    return {"mean":mean,"chain_se":se,"one_sided_working_lower":mean-critical*se}


def analyze(folder, table=None):
    target,frames = load(HERE/"shear_cancel_full_split_means.json")
    target_score = pair_scores(target,table)
    pilot,pframes = load(folder/"displaced-midpoint.json")
    confirm,cframes = load(folder/"displaced-confirmation.json")
    third,tframes = load(folder/"displaced-target.json")
    external = odd_placements()
    a0,b0 = odd_terms(pilot,external)
    a,b = odd_terms(confirm,external)
    assert b0.mean()>0 and b.mean()>0
    ticks = int(np.rint(10**7*a0.mean()/(2*b0.mean())))
    ruler = ticks/10**7
    even = pair_scores(confirm)
    odd = ruler*a-ruler**2*b
    linear,quadratic,smallest,digest = odd_ruler_coefficients(pilot,external)
    cross,cov = odd_grids(third)
    held = cross@(linear.astype(float)/10**7)+cov@(quadratic.astype(float)/10**14)
    second_even = pair_scores(third)
    return {"target_chains":len(target_score),"target_frames":frames,"target_fixed_even":float(target_score.mean()),
            "training":[len(a0),pframes],"training_odd_linear":float(a0.mean()),
            "training_odd_quadratic":float(b0.mean()),"odd_ruler_over_1e7":ticks,
            "confirmation":[len(a),cframes],"confirmation_odd_linear":float(a.mean()),
            "confirmation_odd_quadratic":float(b.mean()),"even":working(even),"odd":working(odd),
            "combined":working(even+odd),"joint_one_sided_working_tails":3,
            "full_odd_test":[len(held),tframes],"full_odd_min_training_eigenvalue":smallest,
            "full_odd_rulers_sha256":digest,"full_odd":working(held,2),
            "full_odd_and_even_chains":len(held[16:]),
            "full_odd_and_even":working((held+second_even)[16:],2)}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--table",type=Path)
    args = parser.parse_args()
    print(json.dumps(analyze(args.data,args.table),indent=2))
