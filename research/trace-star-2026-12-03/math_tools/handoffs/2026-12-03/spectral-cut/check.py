"""Rational checks of the one-private-link cut. No gauge data are sampled."""
from fractions import Fraction as Q
from math import factorial,comb
from pathlib import Path
import hashlib,json,subprocess,sys
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError("assertions required")

def exp_upper(x,n=16):
    return sum(x**i/factorial(i) for i in range(n))+x**n/factorial(n)/(1-x/(n+1))

def verify():
    a=Q(4,10**9)
    b=Q(49,50)
    delta=Q(1,1000)
    for beta in (Q('2.299188'),Q('2.510363')):
        assert 6*beta<16 and 12*beta<31
    x=b+delta
    assert 1-x*x>Q(19,100)**2
    assert x/(1-x*x)+16/Q(19,100)<120
    x=b+10*delta
    assert x*x<Q('7.1')**2*(1-x*x)
    assert 1-b*b>Q(19,100)**2
    assert 1+Q('.071')/Q('.19')<Q('1.4')
    assert 16*(Q('.01')+Q('.071'))<Q('1.3')
    assert Q('1.4')*exp_upper(Q('1.3'))<8
    assert 2*8*Q(1,10)**15/Q('.9')<Q(2,10**14)
    assert Q('.12')*exp_upper(Q('.12'))<Q('.14')
    assert 2*exp_upper(Q('.12'))<3
    assert 2*Q(16,255)*Q('.86')>Q('.1')
    assert a/10-Q(2,10**14)>a/20
    assert (76*Q(8,9))**2*2*(1-b)**3<Q(1,4)
    assert 2*Q(7,22)*Q(19,100)>Q(1,10)
    assert exp_upper(Q(1))**31*20<10**15
    assert a*a*delta*Q(1,10**15)/1200>Q(1,10**38)
    assert 2*b/delta==1960 and 4*1960<8000
    assert a*a/8000/3/1200>Q(5,10**25)
    # cos(t)^j has Fourier modes j-2k, so neither forbidden frequency occurs.
    n=0
    for M in range(2,82,2):
        for j in range(M-1):
            assert sum(comb(j,k) for k in range(j+1) if abs(j-2*k) in (M-1,M+1))==0
            n+=1
        def sinpi2(m):return [0,1,0,-1][m%4]
        assert (-1)**(M//2+1)*(Q(sinpi2(M-1),M-1)-Q(sinpi2(M+1),M+1))/2==Q(M,M*M-1)
    return dict(frequency=16,delta=str(delta),orthogonality=n,finite_lower='1e-38',infinite_lower='5e-25')

if __name__=='__main__':
    for line in (here/'inputs.sha256').read_text().splitlines():
        h,p=line.split()
        assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h,p
    out=verify()
    print(out)
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(out,indent=2)+'\n')
    assert out==json.loads((here/'report.json').read_text())
    if '--full' in sys.argv or '--lean' in sys.argv:
        subprocess.run([sys.executable,'-B',str(here.parent/'spectral-interval/check.py')]+
                       [x for x in ('--full','--lean') if x in sys.argv],cwd=root,check=True)
