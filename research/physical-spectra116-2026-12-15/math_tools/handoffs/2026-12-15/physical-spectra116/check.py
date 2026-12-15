"""Finite exact checks for the single-circle spectral tests in RECORDS.md."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import log
from pathlib import Path
import random
import re

HERE = Path(__file__).resolve().parent
COUNTS = {}


def require(key, test):
    if not test:
        raise AssertionError(key)
    COUNTS[key] = COUNTS.get(key, 0) + 1


def spectra():
    for v in combinations_with_replacement(range(9), 4):
        x = [F(1)] + [F(i, 8) for i in v if i]
        a = sum(x)
        k2 = sum(t*t for t in x)
        p = [t/a for t in x]
        X = a*a/k2
        z = [X*t-1 for t in p]
        d = X/a-1
        require('normalization', sum(p)==1 and sum(t*w for t, w in zip(p,z))==0)
        require('top', d==max(z) and d/(1+d)==(a-k2)/a)
        moment = [sum(t**m for t in p) for m in range(12)]
        V = X*sum(t*w*w for t,w in zip(p,z))
        require('S1', V==X*(X*X*moment[3]-1) and V>=d*d*(1+d))
        for l in (0,1,2,3,7,8):
            c = sum(t*w*w*(1+w)**l for t,w in zip(p,z))
            alt = X**l*(X*X*moment[l+3]-2*X*moment[l+2]+moment[l+1])
            require('S9', c==alt and c>=d*d*(1+d)**l/a)
            for w in z:
                v, y = F(1), 1+2*w
                for i in range(l):
                    v, y = y, 2*(1+2*w)*y-v
                require('Cheb', abs(v)<=1 if w<=0 else v>=1+l*l*2*w)
        ell = F(1, 10000)
        for l in (0, 2, 8):
            pos = X**(l+2)*moment[l+3], 2*X**(l+1)*moment[l+2], X**l*moment[l+1]
            for q, eps in product((1+ell,1/(1+ell)), (-1,1)):
                seen = [v*q**(l+2-i)*(1+ell)**(eps*(-1)**i) for i,v in enumerate(pos)]
                dif = sum((-1)**i*(v-w) for i,(v,w) in enumerate(zip(seen,pos)))
                require('S9-errors', abs(dif)<=((1+ell)**(l+3)-1)*sum(seen))


def full_rank_examples():
    for m in list(range(1,128))+[2**i-1 for i in range(8,90,3)]:
        a, k2 = m+F(1,2), m+F(1,4)
        X = a*a/k2
        d, neg = X/a-1, 1-X/(2*a)
        V = X*(m*d*d+neg*neg/2)/a
        require('spike', d==F(1,4*m+1) and neg==F(2*m,4*m+1))
        require('example', F(1,16)<V<F(1,4) and F(2,5)<=neg<=F(1,2))
        for r in (1,2,3,11):
            require('sign', m*d**r/a<=F(1,4*m)**r and
                    F(2,5)**r/(3*m)<=neg**r/(2*a)<=F(1,2)**r/(2*m))


def readings():
    # Tests only the deterministic implications AFTER the fixed-threshold
    # lemma R18.  No sample here replaces a Wilson scaling family.
    gen = random.Random(496201)
    for j0 in range(1, 14):
        m = [4]
        levels = [True]*(j0+1)
        for i in range(600):
            levels.append(gen.random()<0.52)
            jump = gen.randint(-2,4) if levels[i-j0] or i<j0 else gen.randint(-2,0)
            m.append(max(1,m[-1]+jump))
        X = [max(F(1),F(q)+F(gen.randint(-5,5),3)) for q in m]
        p = [1/v for v in X]
        h = 0
        peak = []
        for v in X:
            h = max(h,v)
            peak.append(h)
        H = m[0]
        seen = set()
        C1 = 4*(j0+1)+4
        for i in range(len(m)-1):
            if m[i+1]<=H:
                continue
            z = i-j0
            if z>=0:
                require('S5', levels[z] and z not in seen and peak[z]-X[z]<=C1)
                seen.add(z)
                require('S6', F(m[i+1]-H,H)<=4*(1+C1)*p[z])
                for b in (0,1,2,5):
                    require('S7', F(m[i+1]-H,H**b)<=4/max(F(1),X[z]-C1)**b)
            H=m[i+1]
        require('peak', abs(max(X)-H)<=F(5,3))
    for k in range(1, 11):
        require('shift', F(1024*16**k,16**(5+k))==F(1,1024))
    for n in range(1, 45):
        for l in range(2,72):
            A=2**(l/8)
            a=1+n/4
            N=2**n
            require('S8', log(A)+N/A**a>=min(log(N)/(2*a),N**0.5)-1e-12)


def check_links():
    for f in HERE.glob('*.md'):
        body = f.read_text()
        for rel in re.findall(r'\]\(([^()\s]+\.md)\)',body):
            require('links', (f.parent/rel).is_file())
        for op,cl in [(r'\[', r'\]'),(r'\(',r'\)'),('{','}')]:
            require('delimiters',body.count(op)==body.count(cl))
        if f.stem=='RECORDS':
            require('numbers', [int(s) for s in re.findall(r'\\tag\{S(\d+)\}',body)]==list(range(1,12)))
    print('Single-circle records',COUNTS,'total',sum(COUNTS.values()))


if __name__=='__main__':
    spectra()
    full_rank_examples()
    readings()
    check_links()
