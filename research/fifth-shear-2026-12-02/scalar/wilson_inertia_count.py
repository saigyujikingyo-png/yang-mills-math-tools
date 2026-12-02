"""Positive eigenvalue counts of one-copy time moment pencils."""

import argparse
from fractions import Fraction as F
from math import lcm


def inertia(matrix):
    """Exact symmetric elimination, including a zero diagonal or a singular form."""
    a = [list(map(F,row)) for row in matrix]
    pos = neg = 0
    while a:
        n = len(a)
        pivot = next((i for i in range(n) if a[i][i]),None)
        if pivot is None:
            pair = next(((i,j) for i in range(n) for j in range(i) if a[i][j]),None)
            if pair is None:
                break
            i,j = pair
            z = a[i][j]
            rest = [k for k in range(n) if k not in (i,j)]
            a = [[a[k][s]-(a[k][i]*a[j][s]+a[k][j]*a[i][s])/z for s in rest] for k in rest]
            pos += 1
            neg += 1
        else:
            p = a[pivot][pivot]
            rest = [k for k in range(n) if k!=pivot]
            a = [[a[k][s]-a[k][pivot]*a[pivot][s]/p for s in rest] for k in rest]
            pos += p>0
            neg += p<0
    return pos,neg,len(matrix)-pos-neg


def positive_counts(moments,q):
    """Count all leading pencils, using a single integer elimination in the regular case."""
    r = len(moments)//2
    if not r or len(moments)!=2*r:
        raise ValueError("supply an even number of moments, starting at s0")
    a = [[moments[i+j+1]-q*moments[i+j] for j in range(r)] for i in range(r)]
    scale = lcm(*(x.denominator for row in a for x in row))
    b = [[int(x*scale) for x in row] for row in a]
    counts = []
    previous = 1
    pos = 0
    for k in range(r):
        det = b[k][k]
        if not det:
            return counts+[inertia([row[:d] for row in a[:d]])[0] for d in range(k+1,r+1)]
        pos += (det>0)==(previous>0)
        counts.append(pos)
        for i in range(k+1,r):
            for j in range(i,r):
                numerator = b[i][j]*det-b[i][k]*b[k][j]
                entry,rem = divmod(numerator,previous)
                assert rem==0
                b[i][j]=b[j][i]=entry
        previous = det
    return counts


def differenced_gamma(shape, size):
    return [sum(w*F(1,(k+i+1)**shape) for i,w in enumerate((1,-2,1))) for k in range(size)]


def interval_count(moments,errors,q):
    """Rigorous lower and upper counts from simultaneous moment radii."""
    if len(moments)!=len(errors) or len(moments)%2 or not moments or min(errors)<0:
        raise ValueError("supply one nonnegative error per moment and an even number of moments")
    r = len(moments)//2
    form = [[moments[i+j+1]-q*moments[i+j] for j in range(r)] for i in range(r)]
    budget = max(sum(errors[i+j+1]+q*errors[i+j] for j in range(r)) for i in range(r))
    out = []
    for shift in (-budget,budget):
        bound = [[v+(shift if i==j else 0) for j,v in enumerate(row)]
                 for i,row in enumerate(form)]
        out.append(inertia(bound)[0])
    return tuple(out)


def direct_checks():
    assert inertia([[0,2,0],[2,0,0],[0,0,0]])==(1,1,1)
    # Exact half-threshold symmetry, including the zero eigenvalue at all odd sizes.
    assert positive_counts([F(1,k+1) for k in range(16)],F(1,2))==[i//2 for i in range(1,9)]
    m = [sum(w*x**k for x,w in ((F(1,4),1),(F(1,2),2),(F(3,4),3)))
         for k in range(16)]
    assert positive_counts(m,F(1,2))[-1]==1
    assert interval_count(m,[F(0)]*len(m),F(1,2))==(1,1)
    assert interval_count([F(1),F(1,2)],[F(0),F(1,10)],F(1,2))==(0,1)
    for shape in (5,6):
        for q in (F(1,3),F(1,2),F(3,4)):
            m = differenced_gamma(shape,18)
            counts = positive_counts(m,q)
            for d,num in enumerate(counts,1):
                g = [[m[i+j+1]-q*m[i+j] for j in range(d)] for i in range(d)]
                assert num==inertia(g)[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size",type=int,default=24)
    parser.add_argument("--q",type=F,default=F(1,2))
    parser.add_argument("--moments",type=F,nargs="+",help="one-copy unnormalized s0, s1, ...")
    parser.add_argument("--errors",type=F,nargs="+",help="simultaneous radii, one per supplied moment")
    args = parser.parse_args()
    if not 0<args.q<1 or args.size<1:
        parser.error("need 0<q<1 and a positive matrix size")
    if args.moments:
        print(positive_counts(args.moments,args.q))
        if args.errors is not None:
            print("certified count interval",interval_count(args.moments,args.errors,args.q))
    else:
        if args.errors is not None:
            parser.error("--errors requires --moments")
        direct_checks()
        for shape in (5,6):
            counts = positive_counts(differenced_gamma(shape,2*args.size),args.q)
            print("Gamma",shape,"positive counts at dimensions 1 through",args.size,counts)
