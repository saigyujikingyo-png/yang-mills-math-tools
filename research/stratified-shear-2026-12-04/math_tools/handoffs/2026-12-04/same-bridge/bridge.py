"""Exact finite-box certificates for the same three time slices and the antipodal source."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import numpy as np
from rows import thermal_tail

def root_bounds(x, digits=55):
    if x<0:
        raise ValueError("negative radicand")
    scale=10**digits
    n=isqrt((x.numerator*scale**2)//x.denominator)
    return F(n,scale), F(n+1,scale)

def ledger(box,s=64):
    if not 2<=s<=140:
        raise ValueError("require 2 <= half width <= 140 on the 288 circle")
    S=lambda k:thermal_tail(box,k)
    y,gram,delta = (F(".803728741"),F("1.3838e-8"),F(1,20)) if box==4 else (
        F(".698840310"),F("1.1967e-8"),F(1,500))
    vol=box**3
    rem=4*vol*(S(286)+S(284))
    lower=gram-rem
    assert lower>0
    amp=8*vol/lower
    rho=rem/lower
    vacuum=1-4*y**(2*s)-4*amp*S(4*s)
    horizon=2*(288-2*s)
    bad=S(horizon)/delta**2+root_bounds(S(4*s)*S(horizon))[1]/delta
    shared=(1-delta)*(vacuum-amp*bad)
    m_error=2*root_bounds(rho)[1]
    circle=max(F(),root_bounds(max(F(),shared))[0]-m_error)**2/(1+rho)
    tv=(S(288)+root_bounds((1+S(8))*S(568))[1])/2
    return dict(s=s,vacuum=vacuum,circle=circle,gram=lower,remote_error=m_error,
                endpoint_bad=bad,delta=delta,short_arc_tv=tv)

def controls():
    # Nested conditional expectations give a nonuniform stationary law and two distinct positive eigenvalues.
    pi=np.array([F(1,4),F(1,4),F(1,2)],dtype=object)
    one=np.tile(pi,(3,1));block=np.array([[F(1,2),F(1,2),0],[F(1,2),F(1,2),0],[0,0,1]],dtype=object)
    eye=np.eye(3,dtype=int)
    v=np.array([F(2),F(0),F(-1)],dtype=object)
    assert pi@v==0
    count=0
    for a,b in [(F(1,4),F(1,3)),(F(1,2),F(1,4)),(F(2,3),F(1,6))]:
        q=(1-a-b)*eye+a*one+b*block
        for n,s in [(6,1),(8,2),(9,3)]:
            qn=[np.linalg.matrix_power(q,k) for k in range(2*n+1)]
            Z=np.trace(qn[2*n])
            S=lambda t:(1-a)**t+(1-a-b)**t
            assert Z==1+S(2*n)
            for c in [(1,-2),(2,1),(-3,2)]:
                f=sum(c[i-1]*(qn[i]@v) for i in (1,2))
                num=sum(c[i-1]*(qn[i]@np.diag(v)@qn[n-i]) for i in (1,2))
                m=num/qn[n]
                vs,vc,de,merr=F(),F(),F(),F()
                for x,z in product(range(3),repeat=2):
                    # Conditional central law is invariant under closure and ground-state transformation.
                    cond=qn[s][x,:]*qn[s][:,z]/qn[2*s][x,z]
                    assert sum(cond)==1
                    def var(w):
                        return cond@(w*w)-(cond@w)**2
                    vs+=pi[x]*qn[2*s][x,z]*var(f)
                    for w in range(3):
                        joint=qn[2*s][x,z]*qn[n-s][z,w]*qn[n-s][w,x]/Z
                        vc+=joint*var(m[:,w])
                        de+=joint*(cond@(m[:,w]**2))
                        merr+=joint*(cond@((m[:,w]-f)**2))
                ds=pi@(f*f)
                # Hilbert-Schmidt norm for the operator acting on L²(pi).
                M=num-np.diag(f)@qn[n]
                hsn=sum(pi[i]/pi[j]*M[i,j]**2 for i,j in product(range(3),repeat=2))
                assert Z*merr==hsn
                budget=max(abs(v))**2*sum(d*d for d in c)*(S(2*n-2)+S(2*n-4))
                assert 0<=Z*de-ds<=budget and hsn<=4*budget
                A=max(abs(f))**2
                assert vs>=ds-4*(pi@((qn[s]@f)**2))-4*A*S(4*s)
                off=S(2*(2*n-2*s))*4+2*root_bounds(S(4*s)*S(2*(2*n-2*s)))[1]
                safe=max(F(),(vs-A*off)/2)
                assert Z*vc>=max(F(),root_bounds(safe)[0]-root_bounds(hsn)[1])**2
                count+=1
    return count

def slow_bits():
    count=0
    for eps in [F(1,10**j) for j in range(1,7)]:
        nodes=[1-j*eps for j in (1,2,3)]
        assert len(set(nodes))==3 and min(nodes)>0
        for span in (1,2,4,8):
            for node in nodes:
                q=node**span
                predictive=sum((1+x*z*q*q)/4*(q*(x+z)/(1+x*z*q*q))**2
                               for x,z in product((-1,1),repeat=2))
                assert 1-predictive==(1-q*q)/(1+q*q)
                count+=1
    return count

def run():
    for box in (4,6):
        x=ledger(box)
        assert x["vacuum"]>F(".8697286" if box==4 else ".9999999999999")
        assert x["circle"]>F(".6654663" if box==4 else ".99799998")
        assert x["short_arc_tv"]<F("3.89e-14" if box==4 else "7.25e-29")
        print("box",box,{k:float(v) for k,v in x.items()})
    print(slow_bits(),"exact same-slice full spatial gain / slow time controls")
    print(controls(),"exact nonuniform stationary bridge, antipodal and residual comparisons")
if __name__=="__main__":
    run()
