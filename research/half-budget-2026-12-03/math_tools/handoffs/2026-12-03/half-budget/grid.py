"""Compile a sparse physical moment row with exact rational coefficients."""
import argparse
from fractions import Fraction as F
from itertools import combinations
from math import prod,comb
from pathlib import Path
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from row import solve


def compile_row(L,times,q):
    times=sorted(times)
    if L<1 or len(times)!=len(set(times)) or any(t<0 or t>=L for t in times) or not 0<q<1:
        raise ValueError('Require distinct times below positive L and 0 < q < 1')
    T=times+[L]
    A=prod((F(L-j,L+j+1) for j in times),start=F(1))
    U=A*A/(2*L+1)
    coeff={i:A*prod(-i-j-1 for j in times)/prod(j-i for j in T if j!=i) for i in T}
    assert coeff[L]==1 and sum(coeff.values())==A
    assert all(sum(coeff[i]/(i+j+1) for i in T)==0 for j in times)
    assert sum(coeff[i]/(i+L+1) for i in T)==U
    w={i:c/(A*q**i) for i,c in coeff.items()}
    bound=F((L+1)**2,2*L+1)
    a={0:-bound}
    for i in T:
        for j in T:
            a[i+j]=a.get(i+j,0)+w[i]*w[j]
    a={i:c for i,c in sorted(a.items()) if c}
    return dict(L=L,E=times,q=str(q),U=str(U),A=str(A),bound=str(bound),
                wave={str(i):str(c) for i,c in w.items()},
                moment={str(i):str(c) for i,c in a.items()},error_per_unit=str(sum(map(abs,a.values()))))


def replay():
    count=points=0
    for L in range(1,9):
        for k in range(L+1):
            for E in combinations(range(L),k):
                q=F(3,4)
                line=compile_row(L,E,q)
                H=solve([[F(1,i+j+1) for i in E] for j in E],[-F(1,L+j+1) for j in E])
                assert F(line['U'])==F(1,2*L+1)+sum(b/(i+L+1) for i,b in zip(E,H))
                if k==L:assert F(line['U'])==F(1,(2*L+1)*comb(2*L,L)**2)
                for x in (F(i,16) for i in range(17)):
                    z=sum(F(c)*x**int(i) for i,c in line['wave'].items())
                    val=sum(F(c)*x**int(i) for i,c in line['moment'].items())
                    assert val==z*z-F(line['bound'])
                    if x<=q:assert val<=0
                    else:assert z>=(x/q)**L
                    points+=1
                count+=1
    atom=F(4,5)
    def fit_atom(L):
        a=solve([[F(1)]],[-atom**L])[0]
        return atom**(2*L)+2*a*atom**L+a*a
    assert all(fit_atom(L)==0 for L in range(1,13))
    return dict(tables=count,values=points,atom_fit_rows=12,example=compile_row(8,[0,1,4,6],F(3,4)),
                full_uniform=[compile_row(i,range(i),F(3,4))['U'] for i in (1,4,8,16)])


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--degree',type=int)
    p.add_argument('--old',default='')
    p.add_argument('--q',type=F,default=F(3,4))
    a=p.parse_args()
    data=replay() if a.degree is None else compile_row(a.degree,[int(x) for x in a.old.split(',') if x],a.q)
    print(json.dumps(data,indent=2))


if __name__=='__main__':main()
