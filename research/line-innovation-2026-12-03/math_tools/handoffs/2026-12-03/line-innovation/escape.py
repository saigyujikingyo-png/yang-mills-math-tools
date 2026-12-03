"""Direct Toeplitz verification of the past envelope. Tail budgets in exact arithmetic."""
import numpy as np
from scipy.linalg import eigvalsh
from fractions import Fraction as Q
from pathlib import Path
import json
here=Path(__file__).resolve().parent

def past():
    rng=np.random.default_rng(921987)
    n=0
    for e in range(8):
        a=np.r_[np.arange(1,11)/12,1-10.0**(-1-e)]
        F=rng.normal(size=(len(a),3))*np.sqrt((1-a)/(1+a))[:,None]
        C=eigvalsh((F.T*((1+a)/(1-a)))@F)[-1]
        c=eigvalsh((F.T*((1-a)/(1+a)))@F)[0]
        assert c>0
        for M in (0,1,2,3,4,6,9,16):
            # complete same-side Toeplitz cost incl. signed mixed terms
            A=[(F.T*a**t)@F for t in range(M+1)]
            gram=np.block([[A[abs(i-j)] for j in range(M+1)] for i in range(M+1)])
            B=np.hstack([a[:,None]**t*F for t in range(M+1)])
            assert eigvalsh(gram)[0]>=c-1e-13
            V=B@np.linalg.solve(gram,B.T)
            envelope=C/c*(-np.expm1((2*M+2)*np.log(a)))/(1+a)**2
            assert eigvalsh(np.diag(envelope)-V)[0]>=-1e-9
            assert np.all(envelope<=C/c*(M+1)*(1-a)+1e-11)
            n+=1
    return n

def tail():
    a=json.loads((here/'measure.json').read_text())['arms']['vacuum']
    assert all(a[i] for i in ('both','PF','PPF'))
    B=Q(29,50)
    assert 100*(1+6*B**12)<67*(1+6*B**6)**2
    out=[]
    for h,j,pos,lower in [(1024,7,False,12288),(1024,6,True,6400),(2,2,False,10),(16,4,False,55)]:
        eta=Q(1,h)
        r=B**j
        if pos:r=r/(2+r)
        t=Q(1,lower)
        assert r**2<eta
        # Compare square-root expression with t without rounding.
        A=eta*(1-r*r)
        D=r*r*(1-eta)
        assert A-D-t>0 and (A-D-t)**2>4*D*t
        out.append(dict(j=j,nonnegative=pos,eta=str(eta),r=str(r),guaranteed=str(t)))
    return out
def sharp():
    n=0
    for h in range(1,25):
        a=np.pi*h/50
        for j in range(1,20):
            r=np.sin(a)*j/20
            u=np.array([np.cos(a),np.sin(a)])
            b=a-np.arcsin(r)
            m=np.sqrt(1-r**2)*np.array([np.cos(b),np.sin(b)])
            assert abs(np.linalg.norm(u-m)-r)<1e-13
            assert abs((m[1]/np.linalg.norm(m))**2-(np.sin(a)*np.sqrt(1-r*r)-r*np.cos(a))**2)<1e-13
            n+=1
    return n
if __name__=='__main__':
    print(json.dumps(dict(past=past(),tails=tail(),equalities=sharp()),indent=2))
