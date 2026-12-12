"""Arithmetic and finite-model checks for CLOCK, TWIST, PAIR and CUBE."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, sqrt
from pathlib import Path
import re

def need(statement, msg):
    if not statement:
        raise ArithmeticError(msg)

def budgets():
    r0, emin, e, t = Q(7,15), Q(47,50), Q(2,3), Q(7,10)
    need(emin>2*r0 and e>r0, "positive cutoff")
    need(min(3*r0/2, e+r0/2, emin-r0/2, 2*e-r0/2)==t>e, "action")
    a = Q(1,50)
    need(Q(7,4)-e-a == Q(319,300)>1+2*a, "short circle")
    need(2*a+Q(3,50)<1 and e+4*a<1, "separation")
    need(e-r0==Q(1,5) and 1-t<1-e, "excited pair margin")
    for order in range(2,1000):
        exponent=Q(47,50)*order
        need(Q(7,4)+3*a*order<exponent, "moment cost")
        need(2*order-2-exponent==Q(53,50)*order-2>0, "ratio")
        r=2*order-2-max(1,(1-t)*order)
        need(r==min(2*order-3,Q(17,10)*order-2)>0,"fast ratio")
    eps=(Q("4.11671973485"),Q("4.11671973489"))
    T=(Q("3.918312863094109891057960123"),Q("3.918312863094109891057960124"))
    need(Q("16.13059589081") < T[0]*eps[0] < T[1]*eps[1] < Q("16.13059589098"),"CUBE")
    need(T[1]*eps[1]<Q("16.131")<eps[0]*Q("3.9186"),"window")
    print("powers (integer 2..999), clock interval",(float(T[0]*eps[0]),float(T[1]*eps[1])))

def quadrature():
    from math import pi
    import numpy as np
    for shape in ((4,4,4),(4,4,11),(5,6,7),(7,4,5)):
        x,w=np.polynomial.legendre.leggauss(96)
        theta=.5*pi*(1+x)**2/4
        jac=.25*pi*(1+x)*w
        for axis in range(3):
            n=shape[axis]
            transverse=[np.arange(size)*2*pi/size for j,size in enumerate(shape) if j!=axis]
            transverse=(2-2*np.cos(transverse[0][:,None])+2-2*np.cos(transverse[1][None,:])).reshape(-1)
            def F(th):
                energy=0
                for p in range(n):
                    a=(2*pi*p+th.reshape((-1,1)))/n
                    b=2*pi*p/n
                    def disp(t):
                        return 2*np.arcsinh(np.sqrt(transverse+4*np.sin(.5*t)**2)/2)
                    energy=energy+np.sum(disp(a)-disp(b),axis=-1)
                return energy
            U=2*F(2*theta)
            need(np.min(U)>0, "angle positivity")
            length=np.prod(shape)**.5/n
            S,T=(2*length*jac@f for f in (np.sqrt(2*U),1/np.sqrt(2*U)))
            need(T<pi*sqrt(2*pi)/4*sqrt(np.prod(shape)/n),"parabolic")
            # simulating several cutoffs checks exact sign and factors in (21),(22)
            for delta in (1e-10,1e-16,1e-20):
                r0=delta**(7/15)
                E=delta**(2/3)*6.535/np.prod(shape)**(1/3)
                active=theta>=r0
                J=U-E
                for W in (0.,delta**(2/3),.002,.25,1.,5.):
                    a=np.zeros_like(theta)
                    ix=active & (J>W+delta**.94/theta)
                    a[ix]=np.sqrt(2*J[ix])*(1-(W+delta**.94/theta[ix])/J[ix])
                    need(np.all(.5*a[ix]**2<=U[ix]-E-W-delta**.94/theta[ix]+5e-14),"margin")
                    y=2*length*jac@a
                    z=np.maximum(0,np.sqrt(2*np.maximum(J,0))-a)
                    need(np.min(z)>=0,"energy sign")
                    need(y>=S-(E+2.01*W)*T-200*delta**.7-1e-12,"action order")
            print(shape,axis,"S,T",format(S,'.12g'),format(T,'.12g'))

def paths():
    # Z_2^2, a common two-state degree of freedom and an independent local gauge bit.
    # The numerator is both an unsigned twisted path sum and a difference of spectra.
    import numpy as np
    n=4
    dims=8
    sym=lambda k,g: (-1)**((k&g).bit_count())
    H=[np.array([[2.9,.11],[.11,1.1]]),
       np.array([[.09,.021],[.021,.011]]),
       np.array([[.011,.007],[.007,.028]]),
       np.array([[.002,.00011],[.00011,.006]])]
    B=np.block([[H[g^k] for k in range(4)] for g in range(4)])
    def solve(b):
        return np.asarray([np.linalg.eigvalsh(sum(sym(k,g)*b[0:2,2*g:2*g+2] for g in range(4)))[::-1] for k in range(4)])
    W=np.log(4/B)
    pert=B*np.exp(-.002*W**2)
    mark=W*(W>5)
    marked=B*np.exp(mark/8)
    cubes=[B,pert,marked]
    ev=[solve(b) for b in cubes]
    need(min(ev[0].flat)>0,"reference spectrum")
    states=np.array(list(product(range(dims),repeat=n)))
    accum=[]
    for k in range(4):
        Wg=np.array([1-sym(k,g) if k else 1 for g in range(4)],dtype=float)/4
        rows=[]
        extra=[]
        for g in range(4):
            x=states.T
            y=np.roll(x,-1,axis=0)
            y[-1]^=2*g
            arr=np.stack([np.prod(b[x,y],axis=0) for b in cubes])
            rows.append(Wg[g]*arr)
            extra.append(np.sum(mark[x,y],axis=0))
        row=np.concatenate(rows,axis=1)
        Z=row.sum(axis=1)
        for b,z,spec in zip(cubes,Z,ev):
            sf=np.sum(spec[0]**n)-(np.sum(spec[k]**n) if k else 0)
            need(abs(z-sf)<1e-10, "sector subtraction")
            # common gauge variable at the last seam, normalized Haar
            Q=np.array([[.8,.2],[.2,.8]])
            T=np.kron(b,Q)
            proj=np.kron(sum(Wg[g]*np.eye(dims)[np.arange(dims)^(g*2)] for g in range(4)),np.full((2,2),.5))
            need(abs(np.trace(proj@np.linalg.matrix_power(T,n))-z)<1e-10,"projected seam")
        prob=row/Z[:,None]
        keep=prob[0]>0
        a,b=prob[0,keep],prob[1,keep]
        cost=-np.log(row[1,keep]/row[0,keep])
        need(-a@cost <= log(Z[1]/Z[0])+1e-14 <= -b@cost+2e-14,"two Jensen bounds")
        need(abs(prob[0]@np.exp(np.concatenate(extra)/8)-Z[2]/Z[0])<1e-13,"positive mark")
        tv=np.sum(abs(a-b))/2
        need(tv<=a@abs(cost)+abs(log(Z[1]/Z[0]))+2e-14,"common event bound")
        cut=(np.arange(dims)//2)
        flip=np.diag([sym(k,g) for g in cut])
        for j in range(2):
            # min-max on each pair and on the entire lower spectral subspace
            rowsum=max(np.sum(abs(B-flip@B@flip),axis=0))
            need(abs(ev[0][0,j]-ev[0][k,j])<=rowsum+1e-14,"paired cut")
        accum.append((Z[0],tv))
    print("exact enumeration",len(states)*16,"paths across four sector tests",accum)

def document():
    folder=Path(__file__).resolve().parent
    tags=[]
    for name in sorted(folder.glob('*.md')):
        s=name.read_text()
        tags+=list(map(int,re.findall(r'\\tag\{(\d+)\}',s)))
        need(s.count(r'\[')==s.count(r'\]'),name.name)
        need(s.count(r'\(')==s.count(r'\)'),name.name)
        for link in re.findall(r'\]\(([^)#]+)',s):
            if '://' not in link:
                need((folder/link).exists(),link)
    need(sorted(tags)==list(range(1,28)),str(tags))
    print("equations",len(tags),"local links and displays verified")

if __name__=="__main__":
    budgets()
    quadrature()
    paths()
    if (Path(__file__).parent/'CUBE.md').exists():
        document()
    print("spatial-clock77 checks passed")
