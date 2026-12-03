"""Exact rational test for a positive conditional variance using any finite spatial word bank."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path


def quadratic(matrix,v):
    return sum(a*x*y for i,x in enumerate(v) for a,y in zip(matrix[i],v))


def negative_direction(matrix):
    """Return a rational vector with negative quadratic form, or None if positive semidefinite."""
    n=len(matrix)
    if not n: return None
    a=matrix[0][0]; row=matrix[0][1:]
    if a<0: return [F(1)]+[F(0)]*(n-1)
    if not a:
        for i,r in enumerate(row,1):
            if r:
                v=[F(0)]*n
                v[i]=1
                v[0]=-(abs(matrix[i][i])+1)/(2*r)
                return v
    tail=[[matrix[i+1][j+1]-(row[i]*row[j]/a if a else 0) for j in range(n-1)] for i in range(n-1)]
    v=negative_direction(tail)
    if v is None: return None
    return [-sum(x*y for x,y in zip(row,v))/a if a else F(0),*v]


def certificate(spec):
    cv=lambda x:F(str(x))
    w=cv(spec['norm_square'])
    b=list(map(cv,spec['cross']))
    n=len(b)
    if w<=0 or not n: raise ValueError('positive source norm and nonempty bank required')
    def matrix(name):
        mat=[list(map(cv,row)) for row in spec[name]]
        if len(mat)!=n or any(len(r)!=n for r in mat) or any(mat[i][j]!=mat[j][i] for i in range(n) for j in range(n)):
            raise ValueError('wrong dimension or symmetry for '+name)
        if negative_direction(mat) is not None: raise ValueError('indefinite '+name)
        return mat
    e=matrix('predicted_gram'); c=matrix('residual_gram')
    zero=[[w*e[i][j]-b[i]*b[j] for j in range(n)] for i in range(n)]
    total=[[zero[i][j]+w*c[i][j] for j in range(n)] for i in range(n)]
    if negative_direction(total) is not None:
        raise ValueError('combined Gram data contradict the source norm')
    v=negative_direction(zero)
    if v is None: return {'zero_compatible':True,'certified_lower':'0'}
    y=sum(x*z for x,z in zip(b,v))**2/w
    outer=quadratic(e,v); active=quadratic(c,v)
    assert 0<=outer<y<=active+outer
    if not outer:
        lam=F(1)
        lower=y/active
    else:
        lam=(y-outer)/(2*y)
        fixed=outer/(1-lam)
        lower=(y-fixed)/(active/lam-fixed)
    assert 0<lower<=1
    return {'zero_compatible':False,'direction':list(map(str,v)),'lambda':str(lam),
            'certified_lower':str(lower)}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',type=Path,help='JSON arrays of rational numbers or strings')
    print(json.dumps(certificate(json.loads(parser.parse_args().file.read_text())),indent=2))
