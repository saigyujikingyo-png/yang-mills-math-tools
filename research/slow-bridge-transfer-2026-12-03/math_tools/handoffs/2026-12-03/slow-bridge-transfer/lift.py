"""Exact Schur tests for orthonormal retained words, for rational inputs only."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from transfer import alpha,b,xi,tau,k,report


def matrix(x):
    a=[[F(v) for v in row] for row in x]
    n=len(a)
    if not n or not all(len(row)==n for row in a):raise ValueError("nonempty square required")
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(n)):
        raise ValueError("symmetry required")
    return a


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def axpy(a,b,f=F(1)):
    return [[x+f*y for x,y in zip(row,col)] for row,col in zip(a,b)]


def eye(n,r=F(1)):
    return [[r if i==j else F(0) for j in range(n)] for i in range(n)]


def psd(a):
    """Zero diagonal entails a zero row. Otherwise take the Schur pivot."""
    while a:
        x=a[0][0]
        if x<0 or (not x and any(a[0])):return False
        if x:
            a=[[a[i][j]-a[0][i]*a[0][j]/x for j in range(1,len(a))] for i in range(1,len(a))]
        else:
            a=[row[1:] for row in a[1:]]
    return True


def inspect(r):
    c,a,h=[matrix(r[x]) for x in ("coarse_T","fine_T","fine_T2")]
    n=len(c)
    if not len(a)==len(h)==n:raise ValueError("match dictionary dimension")
    I=eye(n)
    leakage=axpy(h,mul(a,a),-1)
    for form in (c,a,axpy(I,c,-1),axpy(I,a,-1),axpy(a,h,-1),leakage):
        if not psd(form):raise ValueError("the input violates positive contraction moment bounds")
    margin=eye(n,(1-alpha)*b)
    margin=axpy(axpy(margin,c,alpha),a,-1)
    first=psd(axpy(margin,I,-xi))
    second=psd(axpy(eye(n,xi*tau),leakage,-1))
    # Optional exact coupled inequality, with the same omitted-direction lower bound.
    joint=psd(axpy(margin,leakage,-1/tau))
    if first and second:assert joint
    return dict(retained=first,leakage=second,coupled=joint,
                omitted_required=str(k+tau),
                interpretation="Conditional only. Verify the full omitted complement and the coarse bound separately.")


def test():
    sharp=report()["controls"]["gaussian_sharp"]
    q=F(sharp["T_retained"])
    e=F(sharp["squared_coupling"])
    def trial(extra):
        return inspect(dict(coarse_T=[["3/4"]],fine_T=[[q]],fine_T2=[[q*q+e+extra]]))
    good=trial(0)
    bad=trial(F(1,10000))
    assert good["retained"] and good["leakage"] and good["coupled"]
    assert bad["retained"] and not bad["leakage"] and not bad["coupled"]
    # Correlated two-word example. A_c=diag(.5,.6), A_f=diag(.4,.5).
    other=inspect(dict(coarse_T=[["1/2",0],[0,"3/5"]],fine_T=[["2/5",0],[0,"1/2"]],
                       fine_T2=[["81/500","1/2000"],["1/2000","251/1000"]]))
    assert other["coupled"] and not other["leakage"]
    assert not psd([[F(0),F(1)],[F(1),F(1)]])
    return dict(sharp=good,perturbed=bad,correlated=other)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,help="JSON with coarse_T, fine_T, fine_T2. Fractions may be strings.")
    a=p.parse_args()
    print(json.dumps(inspect(json.loads(a.input.read_text(),parse_float=F)) if a.input else test(),indent=2))
