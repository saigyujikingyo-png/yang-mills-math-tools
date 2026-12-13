"""A finite, one-sided spectral gap-in-a-band certificate.

All operations are rational or integer. This checks a sufficient test on
specified moment budgets. It never treats a model or a tolerance as measured.
Use --example to see which inputs are needed, or pass a JSON record.
"""
import argparse
import json
from fractions import Fraction as Q
from math import ceil, factorial
from pathlib import Path

def inputs(b,h,short,total,offset,degree,first,last,accuracy):
    return dict(b=str(b),h=str(h),short=short,total=total,offset=offset,
                degree=degree,first=first,last=last,accuracy=accuracy)

def example():
    return inputs("1/2","1/24",10,12,3,3,32,22000,75000)

def verify(record):
    """Return the first sufficient separation certificate, or None.

    T_j(z)=sum_i x_i(z)^j, 0 <= x_i(z) <= 1, 1 <= z <= 2.
    For every such z, T_short <= total. For every first <= j <= last,
    T_j - offset differs by <= 2^(-accuracy) from a polynomial in z
    of degree <= degree, with zero constant. The premise must be
    supplied externally. If the count above b+4h differs from offset,
    the interval [b-4h,b+4h] cannot be empty at z=1.
    """
    b,h=Q(record["b"]),Q(record["h"])
    l,B,a,D,m,last,acc=(record[k] for k in
        ("short","total","offset","degree","first","last","accuracy"))
    assert all(type(n) is int and n>=0 for n in (l,B,a,D,m,last,acc))
    assert 4*h<b<1-4*h and l>=1 and D>=1 and m>=2*l and h>0
    assert last>=m
    s=b-3*h
    count=ceil(B*s**(-l))
    span=count+a+1
    L=16*D**2*span  # interval length 1/L
    # Extrapolate at 0 from 1+i/(DL) for i=0,...,D.
    lebesgue=sum(Q(1) if not D else
        abs(prod(Q(-D*L-j,i-j) for j in range(D+1) if i!=j))
        for i in range(D+1))
    assert lebesgue<=Q((4*L*D)**D,factorial(D))
    tol=1 << ((16*ceil(lebesgue)).bit_length())
    # Allocate 1/tol to each of three errors.
    M=m
    lost=Q((count+a)*2**m)*(1-s/2)**M
    while M<=last and lost*tol>1:
        M+=1
        lost*=1-s/2
    if M>last:return None
    # H(x) <= min(1, 2^M x^m) <= (2^ceil(2M/m))^l x^l.
    short_factor=2**(ceil(Q(2*M,m))*l)
    n=ceil(4/h)
    p=1
    while M+n*p<=last:
        tail=Q(4*n*p,4**p)*(count+a+B*short_factor)
        if tail*tol<=1:break
        p+=1
    else:return None
    poly=4*3**M*7**(p*n+1)
    if (poly*tol).bit_length()-1>=acc:return None
    assert poly*tol<=2**acc
    assert max(lost,tail)*tol<=1 and lebesgue*3<tol and 3*8<tol
    return {"m":m,"M":M,"n":n,"p":p,"degrees_used":[m,M+n*p],
            "coefficient_bound_bits":poly.bit_length(),"extrapolation":str(lebesgue),
            "coefficient_error_bits_required":(poly*tol).bit_length(),
            "one_over_width":L,"one_over_each_error":tol}

def prod(it):
    a=1
    for x in it:a*=x
    return a

def test():
    rec=example()
    w=verify(rec)
    assert w
    print("finite interpolation, illustrative inputs only",w)
    assert verify(dict(rec,accuracy=4)) is None
    assert verify(dict(rec,last=40)) is None
    for d in (1,2,4,8):
        q=dict(rec,degree=d,last=200000,accuracy=600000)
        assert verify(q)
    # The constant term is essential; a constant polynomial otherwise
    # transmits an isolated atom for every shape.
    assert 1+Q(7,8)**rec["short"]<=rec["total"]
    print("degree, precision and no-origin controls passed")

if __name__=="__main__":
    assert __debug__
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example",action="store_true")
    p.add_argument("input",nargs="?")
    args=p.parse_args()
    if args.example: print(json.dumps(example()))
    elif args.input:
        result=verify(json.loads(Path(args.input).read_text()))
        print(json.dumps(result) if result else "insufficient budget")
    else:test()
