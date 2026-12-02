"""Try both fixed thermal spectra with the stronger native plaquette and a strictly positive translated Gram."""

import argparse
import gzip
import json
from fractions import Fraction as F
from functools import cache
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import hstack

from gram import geometry, reduced, root_rows, RADIUS, selected_steps
from joined import auxiliary, joined_geometry, old_point_cut, separator
from scalar.ir_two_link_window import moment_twins
from scalar.ward_overlap_attack.indirect import echelon, normalize
from scalar.ward_overlap_attack.indirect_thermal import sparse_matrix
from scalar.ward_overlap_attack.shared_dictionary import read_gzip
from scalar.ward_overlap_attack.twin_native import AMPLITUDE, audit, dot, full_moments, load_model, particular


def calibrated(p,joined):
    raw,cuts,mirrors,radii,w,paths,identity,native,count=load_model()
    gram,seeds,rows,words=geometry()
    pwords={reduced((1,4,-1,-4)),reduced((1,2,-1,-2))}
    if joined:
        combined=joined_geometry()
        seeds={w for row in combined for w in row}
        rows=sorted({r for w in seeds for r in root_rows(w)})
        words=seeds | {w for row in rows for w,_ in row}
    lookup={}
    focus=words|pwords
    for i in range(count):
        word=native(i)
        if word in focus:
            lookup[word]=i
    new=sorted(words-lookup.keys())
    lookup.update({word:count+i for i,word in enumerate(new)})
    def word(i):
        return native(i) if i<count else new[i-count]
    rowset={normalize({lookup[t]:c for t,c in row}) for row in rows}
    # Only old rows supported on the same words can coincide.
    support=set(lookup.values())
    for r in raw:
        if r.keys()<=support:
            rowset.discard(normalize(r))
    raw=raw+[dict(r) for r in sorted(rowset)]
    # Strict 7x7 test: C-p^2 is an interior positive Hankel matrix from six distinct rational nodes.
    # The old anchored blocks share the right leg's depth-one diagonal (translated index sum 2).
    if joined:
        frame=auxiliary(p)
        fixed={lookup[w]:frame(w) for w in seeds}
        assert len(seeds)==83 and len(rows)==577
        require_psd([[fixed[lookup[w]]-p*p for w in row] for row in combined])
        assert old_point_cut(p)<0
    else:
        baseline=p*p+sum(F(k,7)**2 for k in range(1,7))/192
        fixed={i:baseline for i in paths}
        for i in range(6):
            for j in range(6):
                value=p*p+sum(F(k,7)**(i+j) for k in range(1,7))/192
                fixed[lookup[gram[i][j]]]=value
    fixed.update({identity:F(1),**{lookup[v]:p for v in pwords}})
    for matrix in read_gzip("shared_anchored_certificate.json.gz")["native_matrices"].values():
        require_psd([[fixed[j] for j in row] for row in matrix])
    selected={word(i):v for i,v in fixed.items()}
    cut=separator(joined_geometry(),selected.__getitem__)
    assert cut>=0 if joined else cut==old_point_cut(p)<0
    print("joint separator",float(cut),"old rows plus new",len(raw),flush=True)
    shifted=[[fixed[lookup[gram[i][j]]]-p*p for j in range(6)] for i in range(6)]
    require_psd(shifted,strict=True)
    active=set(radii)|paths|{lookup[v] for v in seeds}|set(fixed)
    for _,row in mirrors:
        active.update(row)
    for _,row,_ in cuts:
        active.update(row)
    for ch in w.values():
        for row in ch.values():
            active.update(row)
    return raw,cuts,mirrors,radii,w,fixed,active,word,identity,len(rowset),count,len(new)


def require_psd(matrix,strict=False):
    """Exact Schur pivots, including rows of a singular PSD matrix."""
    a=[list(row) for row in matrix]
    while a:
        pivot=a[0][0]
        assert pivot>0 if strict else pivot>=0
        if not pivot:
            assert not any(a[0])
            a=[row[1:] for row in a[1:]]
        else:
            a=[[a[i][j]-a[i][0]*a[0][j]/pivot for j in range(1,len(a))] for i in range(1,len(a))]


def proposal(inner,fixed,cuts,active,cap):
    ids=sorted(active)
    eq=[r for r,_ in inner.values()]+[r for r,_ in fixed]
    rhs=[0.]*len(inner)+[float(v) for _,v in fixed]
    eqmat=sparse_matrix(eq,ids)
    inequalities=sparse_matrix([r for _,r,_ in cuts],ids)
    bounds=[(0.,float(cap(i))) for i in ids]
    fit=linprog(np.ones(2*len(ids)),A_eq=hstack((eqmat,-eqmat),format="csr"),b_eq=rhs,
                A_ub=hstack((-inequalities,inequalities),format="csr"),b_ub=[-float(h) for _,_,h in cuts],
                bounds=bounds+bounds,method="highs")
    if not fit.success:
        raise RuntimeError(f"Numerical candidate search: {fit.message}")
    x=fit.x[:len(ids)]-fit.x[len(ids):]
    return {i:F(round(2**42*z),2**42) for i,z in zip(ids,x) if z}


def run(p,certificate=None,joined=False):
    raw,cuts,mirrors,radii,w,fixed,active,word,identity,extra,count,newcount=calibrated(p,joined)
    limits={}
    def cap(i):
        if i in radii:
            return radii[i]
        if i not in limits:
            limits[i]=RADIUS**len(selected_steps(word(i)))
        return limits[i]
    report={"plaquette":str(p),"new_equations":extra,"native_word_count":count,"new_word_count":newcount,"cases":[]}
    if joined:
        report["joint_gram_dimension"]=19
    if not certificate:
        direct={j for j,r in enumerate(raw) if r.keys()<=active}
        outer,inner,_,freq=echelon(raw,active,direct)
        @cache
        def expression(i):
            if i in active:
                return {i:F(1)}
            if i not in outer:
                return {}
            z={}
            for k,c in outer[i][0].items():
                if k!=i:
                    for a,v in expression(k).items():
                        z[a]=z.get(a,0)-c*v
            return {k:v for k,v in z.items() if v}
        priced={}
    for n,case in enumerate(moment_twins()["thermal_measures"]):
        moments=full_moments(case)
        goal={(ch,k):AMPLITUDE*(2 if ch=="M" else 1)*v for ch in w for k,v in moments.items()}
        fixed_rows=[({i:F(1)},v) for i,v in sorted(fixed.items())]
        fixed_rows+=[(row,goal[ch,k]) for ch in ("E","M") for k,row in sorted(w[ch].items())]
        fixed_rows+=[(r,F(0)) for _,r in mirrors]
        if certificate:
            values={i:F(v) for i,v in certificate["cases"][n]["coordinates"]}
        else:
            for attempt in range(35):
                print("candidate",n,attempt,"active",len(active),"projected",len(inner),"exterior caps",len(priced),flush=True)
                approx=proposal(inner,fixed_rows,cuts+[cut for pair in priced.values() for cut in pair],active,cap)
                # Restore tight rational inequalities if rounding on a facet requires it.
                bindings=[]
                for repair in range(5):
                    values=particular(fixed_rows+bindings,inner,outer,freq,approx)
                    rawbad,mirrorbad,mombad,cutbad,boxbad=audit(raw,cuts,mirrors,radii,w,values,goal,word,limits)
                    assert not(rawbad or mirrorbad or mombad)
                    print("repair",repair,"violated cuts",len(cutbad),"box",len(boxbad),flush=True)
                    if not cutbad and not boxbad:
                        break
                    bad={name for name,_ in cutbad}
                    bindings.extend((r,h) for name,r,h in cuts if name in bad)
                    bindings.extend(({i:F(1)},cap(i)*(1 if values[i]>0 else -1)) for i,e in boxbad if e and i in active)
                    if not cutbad and all(i not in active for i,_ in boxbad):
                        break
                if not cutbad and not boxbad:
                    break
                outside={i for i,e in boxbad if i not in active}
                if not outside:
                    raise ArithmeticError("Rational repair did not settle")
                for i in outside:
                    ex=expression(i)
                    assert dot(ex,values)==values[i] and i not in priced
                    limit=cap(i)*F(31,32)
                    priced[i]=[(f"box+{i}",ex,-limit),(f"box-{i}",{j:-v for j,v in ex.items()},-limit)]
        assert all(dot(r,values)==h for r,h in fixed_rows)
        assert not any(audit(raw,cuts,mirrors,radii,w,values,goal,word,limits))
        objective=sum(moments[k]*z for k,z in zip(range(2,7),(3,-30,83,-88,32)))/12
        report["cases"].append({"normalized_L":str(objective),"coordinates":[[i,str(v)] for i,v in sorted(values.items()) if v]})
        print("full exact lift",n,len(values),float(objective),flush=True)
    if certificate:
        assert certificate==report
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",type=Path)
    parser.add_argument("--verify",type=Path)
    parser.add_argument("--plaquette",type=F,default=F(12,25))
    parser.add_argument("--joined",action="store_true",help="impose all blocks jointly and root every entry")
    args=parser.parse_args()
    old=json.loads(gzip.decompress(args.verify.read_bytes())) if args.verify else None
    result=run(F(old["plaquette"]) if old else args.plaquette,old,
               old.get("joint_gram_dimension")==19 if old else args.joined)
    if args.write:
        args.write.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
