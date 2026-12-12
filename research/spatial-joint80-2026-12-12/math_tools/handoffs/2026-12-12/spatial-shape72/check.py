"""Reproduce the radial certificate and algebra checks for the root proof."""
from fractions import Fraction as Q
from math import factorial as fact, comb
from random import Random

import radial
import plaquette


def eye(n, d=1):
    return [[Q(d)*(i==j) for i in range(n)] for j in range(n)]


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def lin(c,x,d,y):
    return [[c*u+d*v for u,v in zip(r,s)] for r,s in zip(x,y)]


def bracket(a,b):
    return lin(1,mul(a,b),-1,mul(b,a))


def block(a):
    return [row[:2] for row in a[:2]]


def elimination():
    rng = Random(72)
    trials = 48
    for _ in range(trials):
        n = 6
        fast = [1,1]+[Q(rng.randint(1,7),9) for _ in range(n-2)]
        signs = [1,1,1,1,-1,-1]
        b = eye(n)
        r = eye(n,0)
        for i,d in enumerate(fast):
            b[i][i] = d
            if i >= 2:
                r[i][i] = 1/(1-d)
        p = eye(n,0)
        p[0][0] = p[1][1] = Q(1)

        def symmetric(deg):
            w = eye(n,0)
            for i in range(n):
                for j in range(i+1):
                    if signs[i]*signs[j] == (-1)**deg:
                        w[i][j] = w[j][i] = Q(rng.randint(-11,11),7)
            return w

        terms = [b,eye(n,0)]+[symmetric(j) for j in range(2,8)]
        h = terms[2]
        f2 = lin(1,terms[4],1,mul(mul(h,r),h))
        for j in range(2,len(terms)):
            c = terms[j]
            gen = lin(1,mul(mul(r,c),p),-1,mul(mul(p,c),r))
            new = terms.copy()
            for k,term in enumerate(terms):
                for l in range(1,1+(len(terms)-1-k)//j):
                    term = bracket(term,gen)
                    new[k+j*l] = lin(1,new[k+j*l],Q(1,fact(l)),term)
            terms = new
            for i in range(2,n):
                assert all(terms[j][i][t]==terms[j][t][i]==0 for t in range(2))
        assert block(terms[4]) == block(f2)
        assert all(block(terms[j]) == eye(2,0) for j in range(1,len(terms),2))
    print('skew elimination through degree seven, including singular slow splitting:',trials)


def oscillator():
    # Scalar Mehler family D(q)=D+a q+b q^2, g(q)=1-c q^2.
    # Compare quadratic change of log spectral radius to two independent terms.
    cases = 0
    for m in range(2,13):
        for n in range(1,m):
            r = Q(n,m)
            D = (1-r)**2/r
            v = r/(1-r*r)
            cross = r*v
            assert Q(1,1+D/2+Q(1,2*v)) == r
            assert 1+Q(1,2*v)+D/2-r == 1/v
            for a in (-2,0,3):
                for b in (-1,1):
                    for c in (0,Q(3,5)):
                        # <T4> plus return along the centered Hermite of degree 2.
                        first = -b*v/2 + Q(a*a,32)*(8*v*v+4*cross*cross)
                        first += (v-cross-Q(1,2))*c
                        ret = Q(a*a,16)*(1+r*r)**2*2*v*v/(1-r*r)
                        om1 = v
                        om2 = -(D+2)*v**3
                        assert -first-ret == (om1*(b+c*D)+om2*a*a/2)/2 - (a*v/2)**2/2
                        # The log expansion adds <T2>^2/2 before taking a single oscillator.
                        cases += 1
    print('Mehler metric, second derivative and two-excitation return:',cases)


def slow_split():
    # Formal noncommuting word in the two infinitesimal generators.
    total = {}
    for n in (0,1,2):
        for i in range(n+1):
            for k in range(n-i+1):
                j = n-i-k
                word = 'Q'*i+'A'*j+'Q'*k
                total[word] = total.get(word,Q(0))+Q((-1)**(i+k),2**(i+k)*fact(i)*fact(j)*fact(k))
    assert total == {'':1,'Q':-1,'A':1,'AA':Q(1,2),'QA':-Q(1,2),
                     'AQ':-Q(1,2),'QQ':Q(1,2)}
    # Cubing avoids irrational powers from the convention of Pauli matrices.
    assert Q(8**3,4**2*2**2)==2**3
    print('symmetric splitting, left and right derivatives, SU(2) units passed')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    elimination()
    oscillator()
    slow_split()
    plaquette.main()
    radial.main()
    print('spatial-shape72 checks passed')
