"""Exact Liu–Yang external-column elimination on two zero-momentum Wilson readers."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path
import gzip
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from scalar.energy_range_loop_bound import bessel_upper, heatbath_edges, links, round_up, sd_row
from scalar.energy_range_wilson_loops import connector, inverse, loop_key, parse_reader
from scalar.ward_overlap_attack.attack import expand_raw, signed_row
from scalar.ward_overlap_attack.local_sd import canonical_reader


HERE = Path(__file__).resolve().parent
PERIODS = [4,4,4,12]
BETA = F("2.299188")
RAW = expand_raw(signed_row(1,"overlap",F(3,2),F(1,4)),1,F(1))


@lru_cache(maxsize=400000)
def symmetry_key(word):
    """Quotient a cyclically reduced word by spatial signed permutations and time reversal."""
    if not word:
        return ()
    candidates = []
    temporal = any(abs(d)==4 for d in word)
    longest = 0
    for orientation in (word,inverse(word)):
        for i,first in enumerate(orientation):
            if (temporal and abs(first)!=4) or orientation[i-1]==first:
                continue
            rotated = orientation[i:]+orientation[:i]
            run = 1
            while run<len(rotated) and rotated[run]==first:
                run+=1
            if run<longest:
                continue
            if run>longest:
                longest=run
                candidates=[]
            mapping = {}
            next_space = -3
            for d in rotated:
                if d not in mapping:
                    if abs(d)==4:
                        mapped = -4
                    else:
                        mapped = next_space
                        next_space+=1
                    mapping[d],mapping[-d] = mapped,-mapped
            candidates.append(tuple(mapping[d] for d in rotated))
    if not candidates:
        return ((-4 if temporal else -3),)*len(word)
    return min(candidates)


def reduced(word):
    return symmetry_key(loop_key(word))


def verify_symmetry(words):
    for word in words:
        reference = []
        for axes in permutations((1,2,3)):
            for signs in product((-1,1),repeat=4):
                m = dict(zip((1,2,3,4),[x*y for x,y in zip((*axes,4),signs)]))
                reference.append(loop_key(tuple(m[d] if d>0 else -m[-d] for d in word)))
        assert reduced(word)==min(reference)


def reader(channel):
    if channel=="mixed":
        return dict(canonical_reader(4,1),periods=PERIODS)
    raw = []
    # E_1 = D_1 - (D_1+D_2+D_3)/3. These are half-trace coefficients.
    for j,weight in ((1,F(2,3)),(2,F(-1,3)),(3,F(-1,3))):
        raw.append({"offset":[0]*4,"path":[j,4,-j,-4],"weight":str(weight)})
    for i,j,weight in ((1,2,F(1,3)),(1,3,F(1,3)),(2,3,F(-2,3))):
        for t in (0,1):
            raw.append({"offset":[0,0,0,t],"path":[i,j,-i,-j],"weight":str(weight/2)})
    return {"periods":PERIODS,"step_links":1,"left":raw,"right":raw}


def normalize(values):
    values = {w:c for w,c in values.items() if c}
    if not values:
        return ()
    g = 0
    for c in values.values():
        g=gcd(g,abs(c))
    if values[min(values)]<0:
        g=-g
    return tuple(sorted((w,c//g) for w,c in values.items()))


def merged(terms):
    line=defaultdict(int)
    for w,c in terms:
        line[w]+=c
    return normalize(line)


@lru_cache(maxsize=300000)
def glue(a,b,route):
    return tuple(sorted((reduced(a+route+b+inverse(route)),reduced(a+route+inverse(b)+inverse(route)))))


def geometry(channel):
    _,periods,left,right=parse_reader(reader(channel))
    target=defaultdict(F)
    trace_rows=set()
    # S0 contains the actual axis-ordered single-trace representation of the full spatial sum.
    for spatial in product(range(4),repeat=3):
        for k,c in RAW.items():
            for ob,a,wa in left:
                for pb,b,wb in right:
                    end=tuple(x+y for x,y in zip(pb,(*spatial,0)))
                    path=connector(ob,end,int(k),periods)
                    # Reverse the axis ordering without changing any component displacement.
                    other=tuple(d for ax in (4,3,2,1) for d in path if abs(d)==ax)
                    primary=glue(a,b,path)
                    for w in primary:
                        target[w]+=c*wa*wb/2
                    alternate=glue(a,b,other)
                    via=glue(a,b,(1,2,-1,-2)+path)
                    # Compare the two placements to a common auxiliary routing and include
                    # the direct comparison in the baseline if it already lies in S0.
                    for first,last in combinations((primary,alternate,via),2):
                        eq=merged([(w,1) for w in first]+[(w,-1) for w in last])
                        if eq:
                            trace_rows.add(eq)
    return {w:c for w,c in target.items() if c},trace_rows


def roots(word):
    e=links(word,PERIODS)
    counts=Counter(e)
    forms=set()
    for i,d in enumerate(word):
        if counts[e[i]]!=1:
            continue
        if d>0:
            forms.add(word[i:]+word[:i])
        else:
            inv=inverse(word)
            pos=len(word)-1-i
            forms.add(inv[pos:]+inv[:pos])
    return sorted(forms)


@lru_cache(maxsize=20000)
def root_rows(word):
    result={}
    for root in roots(word):
        raw=sd_row(root,BETA,PERIODS)
        eq=merged((symmetry_key(w),int(c*BETA.denominator)) for w,c in raw.items())
        if eq:
            result.setdefault(eq,root)
    return result


def submul(dest,other,factor):
    for key,val in other.items():
        remainder=dest.get(key,0)-factor*val
        if remainder:
            dest[key]=remainder
        elif key in dest:
            del dest[key]


def echelon(indexed, targetids, direct_ids):
    outside={}
    internal={}
    projected=[]
    order=sorted(range(len(indexed)),key=lambda i:(i not in direct_ids,len(indexed[i]),i))
    counts=Counter(w for r in indexed for w in r if w not in targetids)
    def outpivot(row):
        return min((w for w in row if w not in targetids),key=lambda w:(counts[w],w),default=None)
    # With the least-frequent exterior pivot first, private variables require no arithmetic expansion.
    for i in order:
        row={w:F(c) for w,c in indexed[i].items()}
        proof={i:F(1)}
        while row:
            ex=outpivot(row)
            inner=ex is None
            pivot=min(row) if inner else ex
            pool=internal if inner else outside
            if pivot in pool:
                base,base_proof=pool[pivot]
                factor=row[pivot]
                submul(row,base,factor)
                submul(proof,base_proof,factor)
            else:
                factor=row[pivot]
                row={w:v/factor for w,v in row.items()}
                proof={w:v/factor for w,v in proof.items()}
                pool[pivot]=(row,proof)
                if inner:
                    check=defaultdict(F)
                    for r,multiplier in proof.items():
                        for w,val in indexed[r].items():
                            check[w]+=multiplier*val
                    assert {w:v for w,v in check.items() if v}==row
                    projected.append((row,proof,i in direct_ids))
                break
    return outside,internal,projected,counts


def upper_with_constraints(target,radii,projected):
    ids=sorted(target)
    n=len(ids)
    p=len(projected)
    unconstrained=sum(abs(target[w])*radii[w] for w in ids)
    if not projected:
        return unconstrained, []
    to_col={w:i for i,w in enumerate(ids)}
    indices,columns,entries=[],[],[]
    for k,(row,_,_) in enumerate(projected):
        for w,c in row.items():
            column=to_col[w]
            indices.extend((column,n+column))
            columns.extend((k,k))
            entries.extend((-float(c),float(c)))
    for i in range(n):
        indices.extend((i,n+i))
        columns.extend((p+i,p+i))
        entries.extend((-1.,-1.))
    matrix=coo_matrix((entries,(indices,columns)),shape=(2*n,p+n)).tocsr()
    c=np.asarray([float(target[w]) for w in ids])
    result=linprog([0.]*p+[float(radii[w]) for w in ids],A_ub=matrix,b_ub=np.r_[-c,c],
                 bounds=[(None,None)]*p+[(0,None)]*n,method="highs")
    assert result.success
    y=[F(float(x)).limit_denominator(100000) for x in result.x[:p]]
    residual=dict(target)
    for v,(row,_,_) in zip(y,projected):
        if v:
            submul(residual,row,v)
    bound=sum(abs(val)*radii[w] for w,val in residual.items())
    return bound,y


def run(channel):
    target,trace=geometry(channel)
    verify_symmetry(list(sorted(target))[:5])
    sd={}
    for w in target:
        sd.update(root_rows(w))
    original=sorted(trace | sd.keys())
    dictionary=sorted({w for eq in original for w,_ in eq}|set(target))
    word_id={w:i for i,w in enumerate(dictionary)}
    assert () not in dictionary
    indexed=[{word_id[w]:c for w,c in eq} for eq in original]
    coeff={word_id[w]:v for w,v in target.items()}
    direct={i for i,r in enumerate(indexed) if set(r)<=set(coeff)}
    outside,inside,projected,counts=echelon(indexed,set(coeff),direct)
    f=dict(coeff)
    for pivot in sorted(inside):
        if pivot in f:
            submul(f,inside[pivot][0],f[pivot])
    assert f
    free=max(f,key=lambda w:abs(f[w]))
    witness={free: F(1 if f[free]>0 else -1)}
    def solve(pool,pivots):
        for p in pivots:
            row=pool[p][0]
            v=-sum(c*witness.get(w,F()) for w,c in row.items() if w!=p)
            if v:
                witness[p]=v
    solve(inside,sorted(inside,reverse=True))
    solve(outside,sorted(outside,key=lambda w:(counts[w],w),reverse=True))
    for row in indexed:
        assert sum(v*witness.get(w,0) for w,v in row.items())==0
    a=bessel_upper(6*BETA)
    scale=a*a/max(abs(v) for v in witness.values())
    lower=sum(v*witness.get(w,0) for w,v in coeff.items())*scale
    assert lower>0
    radii={w:a**len(heatbath_edges(dictionary[w],PERIODS)) for w in coeff}
    directproj=[r for r in projected if r[2]]
    before,y_direct=upper_with_constraints(coeff,radii,directproj)
    after,y=upper_with_constraints(coeff,radii,projected)
    unconstrained=sum(abs(c)*radii[w] for w,c in coeff.items())
    assert after>=lower and before>=lower
    def rat(row):
        return [[w,str(v)] for w,v in sorted(row.items()) if v]
    inds={i for _,proof,isd in projected if not isd for i in proof}
    summary={"channel":channel,"periods":PERIODS,"spatial_projection":"sum over all 64 relative displacements",
          "beta":str(BETA),"field":reader(channel)["right"],"raw_W_coeff":{str(k):str(v) for k,v in RAW.items()},
          "target_words":len(target),"target_word_lengths":[min(map(len,target)),max(map(len,target))],
          "extended_words":len(dictionary),"external_words":len(dictionary)-len(target),
          "one_edge_SD_rows":len(sd),"rerouting_trace_rows":len(trace),"unique_raw_rows":len(indexed),
          "raw_internal_rows":len(direct),"direct_independent":len(directproj),"external_rank":len(outside),
          "projected_independent":len(inside),"indirect_rank_gain":len(inside)-len(directproj),
          "upper_heat_box":round_up(unconstrained),"upper_direct":round_up(before),"upper_with_indirect":round_up(after),
          "full_system_positive_feasible_exact":str(lower),"full_system_positive_feasible":float(lower),
          "nonzero_indirect_proofs_using_SD":sum(any(original[i] in sd for i in pr) for _,pr,d in projected if not d),
          "source_SD_rows_in_indirect_proofs":sum(original[i] in sd for i in inds),
          "number_nonzero_final_multipliers":sum(v!=0 for v in y)}
    snap={"summary":summary,"word_table":dictionary,"target":rat(coeff),
          "raw_rows":[{"entries":list(sorted(row.items())),"SD_root":sd.get(eq),"trace":eq in trace}
                      for row,eq in zip(indexed,original)],
          "projected":[{"row":rat(row),"multipliers_of_raw_rows":rat(proof),"direct":d} for row,proof,d in projected],
          "projected_dual":list(map(str,y)),"direct_dual":list(map(str,y_direct)),
          "exact_upper_with_indirect":str(after),"exact_upper_direct":str(before),
          "feasible_w_scaled":rat({w:v*scale for w,v in witness.items()}),
          "loop_upper_radius":"I2(6 beta)/I1(6 beta) rational upper to the number of independent edges (at most two)"}
    return summary,snap


def main():
    result,certificates=[],[]
    for channel in ("mixed","shear"):
        summary,cert=run(channel)
        result.append(summary)
        certificates.append(cert)
        print(json.dumps(summary,ensure_ascii=False),flush=True)
    (HERE/"indirect.json").write_text(json.dumps(result,indent=2)+"\n")
    blob=json.dumps(certificates,separators=(",",":")).encode()
    (HERE/"indirect_certificate.json.gz").write_bytes(gzip.compress(blob,mtime=0))


if __name__=="__main__":
    main()
