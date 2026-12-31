"""Integer and Decimal calibration for Race. No Wilson sampling."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from itertools import product
from math import comb
from pathlib import Path
import re

def signed():
    nse=0
    for M in range(1,81):
        b=F(comb(2*M,M),4**M)
        assert sum(F(comb(2*j,j),4**j*(2*j-1)) for j in range(1,M+1))==1-b
        assert sum(F(comb(2*j,j),4**j) for j in range(M))==2*M*b
        for i in range(11):
            p=F(i,10)
            z=2*p*(1-p)
            hit=sum(F(comb(2*j,j),4**j*(2*j-1))*(1-(1-z)**j) for j in range(1,M+1))
            hit+=b*(1-(1-z)**M)
            assert hit**2<=z<=(hit+b)**2
            nse+=1
    trials=0
    for a,b,c,d in product(range(1,9),repeat=4):
        # two atoms and their reversals, unnormalized
        p=[a*a,b*b,c*c,d*d]; q=[p[1],p[0],p[3],p[2]]
        for t in [F(1,2),F(1),F(3,2),F(2)]:
            m=[t**2,1/t**2,t**2,1/t**2]
            diff=sum(x*y for x,y in zip(p,m))-2*(a*b+c*d)
            assert diff==(a*t-b/t)**2+(c*t-d/t)**2
            trials+=1
    print('truncated votes',nse,'two-pair scores',trials)

def powers():
    count=0
    for h,a,b,c in product(range(1,10),repeat=4):
        # normalize the weights as y=alpha*w with F(1)=F(2)
        n=sum([h,a,b,c])
        z=h*h+a*a+b*b+c*c
        y=[F(i*n,z) for i in [h,a,b,c]]
        X=sum(y)
        F4=sum(i**4 for i in y)
        for add in [F(0),F(1,3),F(1),F(2)]:
            G8=F4+add
            if G8>X*X:
                continue
            u=1/X; v=G8/(X*X)
            L=X-X*X/G8
            assert 0<=L==(v-u)/(v*u)
            assert X-X*X/F4<=L
            assert (1-L/X)**4<=X/G8
            if 2*L<=X:
                assert F4-X<=2*L
            else:
                assert X<2*L
            assert sum(i**32 for i in y)<=X**16
            count+=1
    print('calibrated spectra',count)

def extremes():
    getcontext().prec=520
    for j in range(2,11):
        r=D(10)**j
        a=r**-4
        m=r**3
        for b in [2,4]:
            c=(-a).exp()
            x=r**(-b)
            trace=1+(c*x)**2+(m-1)*x*x
            assert 1-c*c/trace<2/r
            rank=(1+c*x+(m-1)*x)**2/trace
            assert abs(rank/(r*r if b==2 else D(1))-1)<3/r
        # log of ratios, 520 digits resolve the smallest O(r^-36) ratio increment
        M=r**40
        X=(M+r)**2/(M+r*r)
        ratio=(1+(r**4/M))*(1+r/M)**2/(1+r**2/M)**3
        L=X*(1-1/ratio)
        E=X*((1+r/M).ln()+(1+r**32/M).ln()-2*(1+r**16*r.sqrt()/M).ln())/2
        assert abs(L/r**4-1)<4/r**2
        assert abs(2*E/r**32-1)<1/r
        assert abs(2*E/L**8-1)<32/r**2
    print('star pair and volume powers 9 families, decimal precision',getcontext().prec)
    for title in ['Race.md','Review.md','Window.md','Kernel.md']:
        p=Path(__file__).with_name(title)
        for ref in re.findall(r'\]\(([^)]+\.md)\)',p.read_text()):
            assert (p.parent/ref).is_file(),ref
    print('local references OK')

if __name__=='__main__':
    signed()
    powers()
    extremes()
