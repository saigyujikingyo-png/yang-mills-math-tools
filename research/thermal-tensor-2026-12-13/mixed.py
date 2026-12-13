"""Witnesses for (A1). Only integer congruences and rational squared norms."""
from fractions import Fraction as F
from math import gcd,prod
from pathlib import Path
import json,sys


def integer(x):
    if type(x)!=int:
        raise ValueError("integer required")
    return x


def rational(x):
    if type(x) not in (str,int):
        raise ValueError("give a rational string or an integer")
    return F(x)


def matrix(a,mode):
    if not isinstance(a,list) or not a or not a[0] or any(len(x)!=len(a[0]) for x in a):
        raise ValueError("nonempty rectangular array required")
    return [[mode(t) for t in r] for r in a]


def approx(item,n,m,mode):
    L=matrix(item["left"],mode)
    R=matrix(item["right"],mode)
    d=len(R)
    if len(L)!=n or len(L[0])!=d or len(R[0])!=m:
        raise ValueError("shape error")
    return d,[[sum(x*y for x,y in zip(r,c)) for c in zip(*R)] for r in L]


def certify(item):
    k=integer(item["k"])
    A=matrix(item["A"],integer)
    n,m=len(A),len(A[0])
    if k<1 or k>min(n,m):
        raise ValueError("bad order")
    def error(Y):
        return [x-y for r,s in zip(A,Y) for x,y in zip(r,s)]
    used=right=1
    for mat in item["modular"]:
        q=integer(mat["q"])
        if q<2 or gcd(q,used)!=1:
            raise ValueError("reused prime factor")
        d,Y=approx(mat,n,m,integer)
        if any(e%q for e in error(Y)):
            raise ValueError("wrong modular witness")
        used*=q
        right*=q**(2*max(0,k-d))
    ladder=[(0,F(sum(x*x for row in A for x in row)))]
    for mat in item["real"]:
        d,Y=approx(mat,n,m,rational)
        if not ladder[-1][0]<d<k:
            raise ValueError("orders must increase up to k-1")
        ladder.append((d,sum(t*t for t in error(Y))))
    left=prod((x/(h-i))**(h-i) for (i,x),(h,_) in zip(ladder,ladder[1:]+[(k,0)]))
    return dict(excluded=left<right,order=k,real_squared=[[i,str(x)] for i,x in ladder],
                upper=str(left),divisor_squared=str(right),
                ratio=str(right/left) if left else "infinite")


def example():
    mod=[1009,1013,1019,1021]
    weights=[1009000,1013,1019,1021]
    rows=[[(-1)**bin(i&j).count('1') for i in range(16)] for j in range(4)]
    def factors(ids):
        return dict(left=[[weights[j]*rows[j][i] for j in ids] for i in range(16)],
                    right=[rows[j] for j in ids])
    A=approx(factors(range(4)),16,16,integer)[1]
    return dict(A=A,k=5,real=[factors([0])],
                modular=[dict(q=q,**factors([i for i in range(4) if i!=j]))
                         for j,q in enumerate(mod)])


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]]) for j,x in enumerate(a[0]))


def tests():
    ex=example()
    ans=certify(ex)
    assert ans["excluded"]
    assert F("3.1384")<F(ans["ratio"])<F("3.1385")
    assert not certify(dict(ex,real=[]))["excluded"]
    for i in range(4):
        mods=ex["modular"]
        assert not certify(dict(ex,modular=mods[:i]+mods[i+1:]))["excluded"]
    minor=det([r[:4] for r in ex["A"][:4]])
    assert minor!=0
    # The chosen rank-one real approximant is valid mod both 8 and 9.
    v=dict(left=[[1],[2]],right=[[2,3]])
    raw=dict(A=[[2,3],[4,78]],k=2,modular=[dict(v,q=8),dict(v,q=9)],real=[])
    assert not certify(raw)["excluded"]
    for q in (4,5):
        try:
            certify(dict(raw,modular=raw["modular"]+[dict(v,q=q)]))
        except ValueError as e:
            assert ("prime" if q==4 else "wrong") in str(e)
        else:
            raise AssertionError("bad input accepted")
    ident=dict(A=[[1,0],[0,1]],k=2,modular=[],real=[])
    assert not certify(ident)["excluded"] and certify(ident)["ratio"]=="1"
    return dict(nonzero_order_four=minor,ablation_failures=5,
                composite_factors=[8,9],bad_inputs_rejected=2,equality_excluded=False)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("mixed-input.json")
    item=json.loads(path.read_text())
    report=dict(input_certificate=certify(item))
    if len(sys.argv)==1:
        assert item==example()
        report["calibration"]=tests()
    print(json.dumps(report,indent=2))
