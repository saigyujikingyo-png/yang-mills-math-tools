"""Rational two-time tests. Input is a *joint* enclosure, with old columns first."""
import json
from fractions import Fraction as F
from pathlib import Path
import sys

def parse(x):
    if type(x) not in (int, str):
        raise ValueError('supply integers or rational strings')
    return F(x)

def psd(a):
    """Return a witness row for failure, or None for positive semidefinite."""
    n = len(a)
    if not n:
        return None
    d = a[0][0]
    if d < 0:
        return [1]+[0]*(n-1)
    v = a[0][1:]
    sub = [row[1:] for row in a[1:]]
    if not d:
        for i, x in enumerate(v):
            if x:
                b = [0]*(n-1)
                b[i] = 1
                return [-(1+sub[i][i])/(2*x)] + b
    else:
        sub = [[z-x*y/d for z,y in zip(row,v)] for row,x in zip(sub,v)]
    w = psd(sub)
    if w is None:
        return None
    return [-sum(x*y for x,y in zip(w,v))/d if d else 0]+w

def cert(obj):
    a = [[parse(x) for x in row] for row in obj['center']]
    e = [[parse(x) for x in row] for row in obj['radius']]
    n = len(a)
    if n < 2 or len(e)!=n or any(len(row)!=n for row in a+e):
        raise ValueError('square joint matrix with two final target columns required')
    for mat in (a,e):
        if mat != list(map(list,zip(*mat))):
            raise ValueError('matrix must be symmetric')
    if min(map(min,e))<0:
        raise ValueError('negative error radius')
    eta = parse(obj['eta'])
    if not 0 < eta <= 1:
        raise ValueError('require 0 < eta <= 1')
    # Lower and upper Loewner enclosures for the affine block G(eta).
    for i in (n-2,n-1):
        for j in (n-2,n-1):
            a[i][j] *= 1-eta
            e[i][j] *= 1-eta
    for sign in (-1,1):
        mat = [row[:] for row in a]
        for i,row in enumerate(e):
            mat[i][i] += sign*sum(row)
        w = psd(mat)
        if w is None:
            if sign < 0:
                return {'result':'pass'}
            return {'result':'unresolved'}
        if sign > 0:
            val = sum(x*y*t for x,r in zip(w,mat) for y,t in zip(w,r))
            if val >= 0 or not any(w[-2:]):
                raise ValueError('inconsistent input or negative old block')
            return {'result':'excluded','old_and_time':[str(x) for x in w],
                    'upper_quadratic':str(val)}
    raise RuntimeError('unreachable')

def selftest():
    if not __debug__:
        raise ValueError('assertions required')
    # v has equal spectral weights at 1/4,1/2,3/4 and is the only old word.
    m = [sum(F(i,4)**j for i in (1,2,3))/3 for j in range(5)]
    a = [[m[i+j] for j in range(3)] for i in range(3)]
    def run(eta,eps=0,a=a):
        return cert(dict(center=[[str(x) for x in row] for row in a],
                         radius=[[eps]*len(a) for row in a],eta=eta))
    assert run('1/5000','1/1000000')['result']=='pass'
    assert run('1/4')['result']=='excluded'
    assert run('1/5000','1/100')['result']=='unresolved'
    # Old duplicates, an identically zero row, a singular Hankel matrix.
    assert run('1/5000',a=[[a[i][j] for j in [0,0,1,2]] for i in [0,0,1,2]])['result']=='pass'
    assert run('1/5000',a=[[1]*3 for _ in range(3)])['result']=='excluded'
    assert psd([[F(0),F(-3)],[F(-3),F(2)]]) is not None
    print('pair: six rational cases passed')

if __name__=='__main__':
    if sys.argv[1:]==['--test']:
        selftest()
    else:
        print(json.dumps(cert(json.loads(Path(sys.argv[1]).read_text())),indent=2))
