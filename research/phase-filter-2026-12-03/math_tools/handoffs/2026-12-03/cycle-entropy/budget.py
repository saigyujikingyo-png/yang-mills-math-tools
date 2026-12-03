"""Exact cell envelopes, centre-odd lower bounds and inverse binomial rows."""
from fractions import Fraction as F
from math import sqrt, log, log1p
from typing import Callable
import argparse
import json

def address(q, level):
    """Largest absolute coordinate and dyadic ratio bins. Null ties choose first."""
    if len(q)!=4 or level<0:
        raise ValueError('four real coordinates and a nonnegative level required')
    i=max(range(4),key=lambda j:abs(q[j]))
    if not abs(q[i])>0:
        raise ValueError('zero quaternion')
    idx=2*i+int(q[i]<0)
    result=[(idx>>s)&1 for s in (2,1,0)]
    ratios=[F(q[j])/abs(F(q[i])) for j in range(4) if j!=i]
    for _ in range(level):
        for j,x in enumerate(ratios):
            bit=int(x>=0)
            result.append(bit)
            ratios[j]=2*x+1-2*bit
    return tuple(result)

def costs(N,beta,level,tree=True):
    if N<16 or N%8 or level<0 or beta<0:
        raise ValueError('8 divides N, N>=16, beta>=0, level>=0')
    beta=F(beta)
    def m(v):return 2*v+1 if tree else 3*v
    v=N**3
    h=min(F(2),F(7,2*2**level))
    h2=min(F(4),F(12,4**level))
    r2=beta**2*h2*min(12,4+12*h)**2
    b4,bx,b3,bt,bd=[n*r2 for n in (8*m(v),4*m(v//4),6*m(v),4*m(v),2*m(v))]
    return {'W_plus':b4/24, 'W_minus':bx/12+b3/48, 'purity_plus':bt/8,
            'D_log_projected_plus':bd/16, 'D_log_middle_plus':bd/4,
            'bits_positive':8*m(v)*(3+3*level),'bits_D':2*m(v)*(3+3*level)}

def levels(N,beta,tol,tree=True):
    if tol<=0:raise ValueError('positive tolerance required')
    j=0
    while True:
        row=costs(N,beta,j,tree)
        if max(v for k,v in row.items() if not k.startswith('bits'))<=tol:
            return j,row
        j+=1

def centre(k,mu,v):
    """Floating point, not a confidence bound or interval arithmetic."""
    if k<2 or v<=0 or mu**2>v:
        raise ValueError('invalid positive second moment')
    r=mu**2/v
    c=sqrt(1-r)
    if k==2:return log1p(sqrt(r))
    # stable even if 1-c is lost to floating point
    return k*log(((1+c)/2)**(1/k)+(r/(2*(1+c)))**(1/k))

def truncated_harmonic(bit, draw:Callable[[],int], cap):
    """Each draw must be a fresh next bit conditional only on the given prefix."""
    if bit not in (0,1) or cap<1:raise ValueError('invalid bit or cap')
    z=0.
    for j in range(1,cap+1):
        b=draw()
        if b not in (0,1):raise ValueError('nonbinary trial')
        if b==bit:return z
        z+=1./j
    return z

def row(bit,p_draw,q_draw,cap):
    return truncated_harmonic(bit,q_draw,cap)-truncated_harmonic(bit,p_draw,cap)

def tail(c,cap):
    c=F(c)
    if not 0<c<=1 or cap<1:raise ValueError('invalid lower probability or cap')
    return (1-c)**(cap+1)/((cap+1)*c)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('N',type=int)
    p.add_argument('beta',type=F)
    p.add_argument('tolerance',type=F)
    p.add_argument('--no-tree',action='store_true')
    a=p.parse_args()
    l,b=levels(a.N,a.beta,a.tolerance,not a.no_tree)
    print(json.dumps({'level':l,'bounds':{k:str(v) for k,v in b.items()},
                      'approx':{k:float(v) for k,v in b.items()}},indent=2))
