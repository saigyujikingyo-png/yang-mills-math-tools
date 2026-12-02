"""Extend the six translated Wilson legs using exact SU(2) loop equations on the 4^3 x 12 torus."""

import argparse
from fractions import Fraction as F
import gzip
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from scalar.energy_range_loop_bound import links
from scalar.ir_shared_path import half_pair
from scalar.overlap_path_gram import in_half
from scalar.shear_four_link_midpoint import ratio
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, reduced, root_rows
from scalar.ward_overlap_attack.shared_dictionary import HERE, RADIUS, read_gzip, selected_steps, unpack
from scalar.ward_overlap_attack.shared_joint import INPUT
from scalar.ward_overlap_attack.twin_native import TRANSLATED


def key(word):
    return bytes(v+4 for v in word)


def original_dictionary(wanted):
    # Reconstruct shared_joint.load_native's E-then-M indexing and retain only needed coordinates.
    tables = [read_gzip(name) for name in INPUT]
    seen = set()
    ids = {}
    for channel in (1,0):
        sources = (item[channel] for item in tables)
        for source, field in zip(sources, ("word_table","additional_word_table","new_word_table_after_base_and_thermal"), strict=True):
            for path in source[field]:
                k = key(path)
                if k in seen:
                    continue
                if k in wanted:
                    ids[k] = len(seen)
                seen.add(k)
    assert len(seen) == 751292
    return ids


def geometry():
    core = (-4,3,4,-3)
    legs = [(-4,)*d+core+(4,)*d for d in range(6)]
    assert all(in_half(leg,4,-1) for leg in legs)
    gram = [[half_pair(p,q,4) for q in legs] for p in legs]
    seeds = set(w for row in gram for w in row)
    assert len(seeds)==11 and all(gram[i][j]==gram[j][i] for i in range(6) for j in range(6))
    rows = {r for w in seeds for r in root_rows(w)}
    allwords = seeds | {w for r in rows for w,_ in r}
    return gram,seeds,sorted(rows),allwords


def exact_lift(rows, locked, caps):
    """Leave existing coordinates pinned and lift exterior coordinates within their exact heat-bath caps."""
    import numpy as np
    from scipy.optimize import linprog

    unknown = sorted(caps.keys()-locked.keys())
    index = {w:i for i,w in enumerate(unknown)}
    matrix = np.zeros((len(rows),len(unknown)))
    rhs=[]
    basis={}
    for t,row in enumerate(rows):
        source=-sum(c*locked[w] for w,c in row if w in locked)
        rhs.append(float(source))
        free={w:F(c) for w,c in row if w not in locked}
        for w,c in free.items():
            matrix[t,index[w]]=float(c)
        while free:
            pivot=min(free)
            scale=free[pivot]
            if pivot not in basis:
                basis[pivot]=({w:c/scale for w,c in free.items()},source/scale)
                break
            other,value=basis[pivot]
            for w,c in other.items():
                new=free.get(w,0)-scale*c
                if new:
                    free[w]=new
                else:
                    free.pop(w,None)
            source-=scale*value
        if not free and source:
            raise ValueError(f"Exact inconsistency in row {t}: {source}")
    # First minimize a common fraction of each individual cap, then rationally repair the proposal.
    n=len(unknown)
    scaled=matrix*np.array([float(caps[w]) for w in unknown])
    ub=np.column_stack((np.vstack((np.eye(n),-np.eye(n))),-np.ones(2*n)))
    solution=linprog([0]*n+[1],A_ub=ub,b_ub=np.zeros(2*n),A_eq=np.column_stack((scaled,np.zeros(len(rows)))),
                     b_eq=rhs,bounds=[(None,None)]*n+[(0,None)],method="highs")
    if not solution.success:
        raise ValueError(solution.message)
    values=dict(locked)
    for w in unknown:
        if w not in basis:
            values[w]=F(round(solution.x[index[w]]*2**32),2**32)*caps[w]
    for pivot in sorted(basis,reverse=True):
        row,h=basis[pivot]
        values[pivot]=h-sum(c*values[w] for w,c in row.items() if w!=pivot)
    assert all(abs(values[w])<=caps[w] for w in caps)
    assert all(sum(c*values[w] for w,c in row)==0 for row in rows)
    return values,len(basis)


def work(existing=None):
    gram,seeds,rows,allwords=geometry()
    plaquette=reduced((-4,3,4,-3))
    ids=original_dictionary({key(w) for w in allwords | {plaquette}})
    original=read_gzip(TRANSLATED)
    assert ids[key(plaquette)]==original["translated_right_test"]["one_point_id"]
    new_words=sorted(w for w in allwords if key(w) not in ids)
    caps={w:RADIUS**len(selected_steps(w)) for w in allwords}
    onepoint=F(1,8)
    lo,hi=ratio(1,BETA)
    assert lo>F(47916,100000) and hi<F(47917,100000) and lo**2>F(22959,100000)
    header={"periods":PERIODS,"beta":str(BETA),"old_sha256":hashlib.sha256((HERE/TRANSLATED).read_bytes()).hexdigest(),
            "seeds":len(seeds),"new_gram_words":sum(key(w) not in ids for w in seeds),
            "root_rows":len(rows),"row_words":len(allwords),"new_row_words":len(new_words),
            "new_words":[list(w) for w in new_words],"geometry":[[list(w) for w in row] for row in gram],
            "originating_sd_rows":[[[list(w),c] for w,c in row] for row in rows],
            "cases":[]}
    for i,record in enumerate(original["cases"]):
        coords=unpack(record["nonzero_native_words"])
        assert coords[ids[key(plaquette)]]==onepoint
        locked={w:coords.get(ids[key(w)],F(0)) for w in allwords if key(w) in ids}
        for w in seeds:
            assert w not in locked or locked[w]==onepoint
            locked[w]=onepoint
        if existing:
            values=dict(locked)
            assert len(existing["cases"][i]["added"])==len(new_words)
            for w,s in zip(new_words,existing["cases"][i]["added"],strict=True):
                assert w not in locked or F(s)==locked[w]
                values[w]=F(s)
        else:
            values,_=exact_lift(rows,locked,caps)
        assert all(sum(c*values[w] for w,c in row)==0 for row in rows)
        assert all(abs(values[w])<=caps[w] for w in allwords)
        # The complete 7 x 7 Gram is vv^T + 7 ww^T / 64.
        v=[F(1)]+[onepoint]*6
        for a in range(7):
            for b in range(7):
                entry=(F(1) if not (a or b) else onepoint) if not (a and b) else values[gram[a-1][b-1]]
                assert entry==v[a]*v[b]+(F(7,64) if a and b else 0)
        moments={int(k):F(z) for k,z in record["all_E_W"].items()}
        objective=sum(moments[k]*c for k,c in zip(range(2,7),(3,-30,83,-88,32)))/(12*moments[1])
        assert (objective<0)==(i==0)
        header["cases"].append({"sign": "-" if objective<0 else "+","normalized_L":str(objective),
                                "added":[str(values[w]) for w in new_words],
                                "old_nonzero":len(coords),"added_nonzero":sum(bool(values[w]) for w in new_words)})
    if existing:
        assert existing==header
    return header


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    parser.add_argument("--verify", type=Path)
    args=parser.parse_args()
    old=json.loads(gzip.decompress(args.verify.read_bytes())) if args.verify else None
    result=work(old)
    if args.write:
        args.write.write_bytes(gzip.compress(json.dumps(result,separators=(",",":"),sort_keys=True).encode(),mtime=0))
    print({k:result[k] for k in ("seeds","new_gram_words","root_rows","row_words","new_row_words")})
    print([(case["sign"],case["added_nonzero"],float(F(case["normalized_L"]))) for case in result["cases"]])
