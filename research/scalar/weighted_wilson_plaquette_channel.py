"""Rational enclosures for the range of a fourfold SU(2) von Mises convolution."""
from fractions import Fraction as F
from itertools import combinations, product
import json


def envelope(beta, order=54):
    h = 5*F(beta)
    coefficients = [F(1)]
    for j in range(1,order+1):
        coefficients.append(coefficients[-1]*h*h/(j*(j+1)))
    ratio = h*h/((order+2)*(order+3))
    if ratio >= 1:
        raise ValueError("increase the truncation order")
    tail = coefficients[-1]*h*h/((order+1)*(order+2))/(1-ratio)
    def rising(a,n):
        values=[F(1)]
        for j in range(n):
            values.append(values[-1]*(a+j))
        return values
    p = rising(F(3,2),2*order)
    q = rising(F(3),2*order)
    maximum = minimum = F(0)
    for i,a in enumerate(coefficients):
        for j,b in enumerate(coefficients):
            factor=a*b/q[i+j]
            maximum += factor*p[i+j]
            minimum += factor*p[i]*p[j]
    error=tail*(2*sum(coefficients)+tail)
    def rho2(top,bottom):
        return ((top-bottom)/(top+bottom))**2
    upper=rho2(maximum+error,minimum)
    lower=rho2(maximum,minimum+error) if maximum>minimum+error else F(0)
    assert 0<=lower<=upper<1
    scale=10**14
    return dict(beta=str(F(beta)), order=order,
                coefficient_lower_units=int(lower*scale),
                coefficient_upper_units=-((-upper*scale)//1), units="1e-14")


def check_faces(sides):
    axes=range(4)
    def shift(x, i):
        y=list(x)
        y[i]=(y[i]+1)%sides[i]
        return tuple(y)
    def edges(x,i,j):
        return {(x,i),(x,j),(shift(x,i),j),(shift(x,j),i)}
    faces=[edges(x,i,j) for x in product(*(range(n) for n in sides))
           for i,j in combinations(axes,2)]
    for i,j in combinations(axes,2):
        target=edges((0,0,0,0),i,j)
        outside=[p for p in faces if p!=target]
        assert len(outside)+1==len(faces)
        assert max(len(target&p) for p in outside)==1
        assert all(sum(e in p for p in outside)==5 for e in target)


if __name__=="__main__":
    for periods in [(3,3,3,3),(3,3,3,12),(4,4,4,4),(6,6,6,24)]:
        check_faces(periods)
    print(json.dumps([envelope(b) for b in ("31/400","2.299188","2.510363")],indent=2))
