"""Exact-rational interval operations. Input enclosures must hold simultaneously."""
from fractions import Fraction as Q
from itertools import product

def rational(x):
    if not isinstance(x,(int,str,Q)):
        raise TypeError("use integers, fractions, or decimal strings")
    return Q(x)

def pair(x):
    a,b=map(rational,x)
    if a>b:
        raise ValueError("inverted interval")
    return a,b

def purity_cap(M,x):
    x=rational(x)
    if not (isinstance(M,int) and M>=2 and 0<x<=1):
        raise ValueError("M >= 2, 0 < x <= 1")
    k0=(M*x)//(1+x)
    def f(k):
        return (k+(M-k)*x*x)/(k+(M-k)*x)**2
    return max(f(max(1,k0)),f(min(M,k0+1)))

def exclude_cube(M,x_lower,ratio_lower):
    """CB4 on the r-cube. ratio = Z((2r)^4)/Z(r^4)^16, x = exp(-r E)."""
    a=rational(ratio_lower)
    if not 0<=a<=1:
        raise ValueError("invalid cube ratio lower endpoint")
    return a>purity_cap(M,x_lower)**8

def record_jump(w,logtrace2,logtrace4):
    """One RC3 summand. Return its enclosing interval."""
    w=rational(w)
    if w<=0:
        raise ValueError("w must be positive")
    a,b=pair(logtrace2); c,d=pair(logtrace4)
    if not (0<=b and 0<=d and c<=b):
        raise ValueError("inconsistent Markov trace intervals")
    return max(Q(0),(c-b/8)/w), max(Q(0),(d-a/8)/w)

def signed_pressure(r,R,rows):
    """CB3. Each row is (beta, interval of mean d_r, interval of mean d_R)."""
    if not (isinstance(r,int) and isinstance(R,int) and 4<=r<R):
        raise ValueError("invalid cube sizes")
    rows=[(rational(b),pair(x),pair(y)) for b,x,y in rows]
    if not rows or rows[0][0]!=0:
        raise ValueError("start at zero")
    for _,x,y in rows:
        if any(t[1]<0 or t[0]>2 for t in [x,y]):
            raise ValueError("outside physical support")
    lo=hi=Q(0)
    for (b,x,y),(c,v,w) in zip(rows,rows[1:]):
        if c<=b or x[1]<v[0] or y[1]<w[0]:
            raise ValueError("violated node or monotonicity condition")
        lo+=(c-b)*(w[0]-x[1])
        hi+=(c-b)*(y[1]-v[0])
    if hi<0:
        raise ValueError("contradicts nonnegative cube excess")
    return 6*R**4*max(Q(0),lo),6*R**4*hi

if __name__=="__main__":
    count=0
    for M in range(2,9):
        for x in map(Q,["1/20","1/3","2/3","1"]):
            cap=purity_cap(M,x)
            assert not exclude_cube(M,x,cap**8)
            assert exclude_cube(M,x,(1+cap**8)/2)
            vals=[]
            for tail in product([x,(1+x)/2,Q(1)],repeat=M-1):
                row=(1,)+tail
                vals.append(sum(a*a for a in row)/sum(row)**2)
                count+=1
            assert max(vals)==cap
    assert record_jump(2,("2","3"),("1","2"))==(Q(5,16),Q(7,8))
    assert record_jump(1,("10","10"),("0.1","0.1"))==(0,0)
    assert signed_pressure(4,8,[(0,(1,1),(1,1)),(1,("1/2","1/2"),("3/4","3/4"))])==(0,3*8**4)
    try:
        signed_pressure(4,8,[(0,(1,1),(1,1)),(1,(2,2),(1,1))])
    except ValueError:
        pass
    else:
        raise AssertionError("accepted increasing mean")
    print("CB4 exact rational spectra",count,"including equality. CB3/RC3 signed intervals OK.")

