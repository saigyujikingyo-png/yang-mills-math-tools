"""Uniform exact-arithmetic truncation bound for both four-link moments at the measured beta."""
from fractions import Fraction as F
from math import prod,factorial

def bound():
    beta=F(23,10);r=5*beta;n=17
    # The derivative in the backward Bessel-ratio recurrence is no larger than this product.
    err=max(prod((r/(2*(k+1)))**2 for k in range(j,37)) for j in range(1,19))
    assert 82*err<F(1,2)
    # Each true ratio is at most one. Telescoping up to 82 factors costs
    # (1+err)^N-1 <= N err/(1-N err) <= 2N err.
    low=sum((j+1)*(j+3)*2*(5*j+2)*err for j in range(17))
    first=(n+1)*((r/2)**n/factorial(n+1))**4*(beta/2)**(n-2)/factorial(n-2)
    assert F(n+2,n+1)*(r/(2*(n+2)))**4*beta/(2*(n-1))<F(1,2)
    e=low+2*first
    x=2*beta
    assert sum(x**j/factorial(j) for j in range(23))+2*x**23/factorial(23)<100
    assert e<F(1,100)
    ratio=2*e/(F(1,100)-e)
    assert ratio<F(1,10**17)
    return ratio

if __name__=="__main__":print("Uniform absolute normalized four-link moment truncation error",float(bound()))
