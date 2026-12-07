#!/usr/bin/env python3
"""GA1--GA3 reproducible exact-algebra and explicitly numerical controls.
Not an interacting SU(2) Monte Carlo simulation or a continuum certificate.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import hashlib
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad
import mpmath as mp
mp.mp.dps = 80

def m(x):
    return mp.mpf(x.numerator)/x.denominator if isinstance(x,F) else mp.mpf(x)

def emit(label, data):
    print(json.dumps({'id':label, **data},sort_keys=True))

def scalar_h(e):
    return mp.log(1+e/2)/2-mp.log(1+e)/4

def ga1():
    es=[F(-1,4),F(1,5),F(1,8),F(-1,10)]
    vs=[F(1,9),F(-1,7),F(1,11),F(1,13)]
    q=max(abs(x) for x in es)
    eta2=sum(x*x for x in es)
    v2=sum(x*x for x in vs)
    neglog=sum(scalar_h(m(x)) for x in es)+sum(m(v*v)/(8*(1+m(e)/2)) for e,v in zip(es,vs))
    upper=m(eta2)/(16*(1-m(q)/2)*(1-m(q)))+m(v2)/(8*(1-m(q)/2))
    assert neglog <= upper
    # Direct matrix Gaussian integral on diagonal covariance agrees.
    c0=mp.eye(4); c1=mp.diag([1+m(e) for e in es]); avg=(c0+c1)/2
    v=mp.matrix([m(x) for x in vs])
    direct=(mp.det(c0)*mp.det(c1))**mp.mpf('.25')/mp.sqrt(mp.det(avg))*mp.exp(-(v.T*(avg**-1)*v)[0]/8)
    assert abs(direct-mp.exp(-neglog))<mp.mpf('1e-70')
    emit('GA1-affinity-budget',{'status':'80-digit formula verification; analytic inequality in note','affinity':str(direct),'negative_log_affinity':str(neglog),'upper':str(upper)})
    epsilon=mp.mpf('.25')
    h=scalar_h(epsilon)
    emit('GA1-smooth-kernel-countercontrol',{'relative_eigenvalue':'.25','rows':[{'modes':n,'affinity':str(mp.exp(-n*h)),'eta_squared':str(n*epsilon**2)} for n in [1,4,16,64,256,1024,4096]]})
    emit('GA1-soft-mode-countercontrol',{'alpha_squared':'1/100','rows':[{'g':str(g),'relative_covariance_change':str(F(1,100)/(g*g))} for g in [F(1,10),F(1,100),F(1,1000)]]})

def lattice_cov(N, b, shift):
    ks=np.indices((N,)*4,dtype=float)
    eig=np.zeros((N,)*4)
    for j in range(4):
        eig+=4*np.sin(np.pi*(ks[j]+shift[j])/N)**2
    inv=np.zeros_like(eig)
    np.divide(1,eig,out=inv,where=eig>1e-14)
    table=np.fft.ifftn(inv)
    coords=np.array(list(itertools.product(range(b),repeat=4)))
    d=coords[:,None,:]-coords[None,:,:]
    idx=tuple((d[:,:,j]%N) for j in range(4))
    phase=np.exp(2j*np.pi*np.tensordot(d,np.array(shift),axes=([-1],[0]))/N)
    cov=table[idx]*phase
    assert np.max(np.abs(cov.imag))<1e-12
    return cov.real

def ga2():
    # A four-dimensional rational spectral trace certificate.
    cutoff=4
    S=sum((F(1,(1+sum(k*k for k in ks))**4) for ks in itertools.product(range(-cutoff,cutoff+1),repeat=4)),F(0))
    tail=F(20,cutoff**4)
    bound=S+tail
    alpha=F(1,4); b=alpha*alpha
    L=m(b)*mp.sqrt(m(bound))/(2*mp.sqrt(2)*(1-m(b)))
    assert L < mp.pi/2
    emit('GA2-four-dimensional-S4-certificate',{'status':'exact rational finite sum plus proved shell tail','cutoff':cutoff,'sum_rational':str(S),'tail_rational':str(tail),'S4_upper_decimal':str(m(bound)),'alpha':'1/4','M_over_c':1,'length_upper':str(L),'threshold_alpha_squared_upper':str(mp.sqrt(2)*mp.pi/(mp.sqrt(m(bound))+mp.sqrt(2)*mp.pi))})
    # Chosen Gaussian path formula, including a nonzero mean.
    es=np.array([-.25,.2,.125,-.1]); vs=np.array([1/9,-1/7,1/11,1/13])
    length,err=quad(lambda t:.5*np.sqrt(np.sum(vs*vs/(1+t*es))+.5*np.sum((es/(1+t*es))**2)),0,1,epsabs=1e-13,epsrel=1e-13)
    q=max(abs(es)); boundL=np.linalg.norm(vs)/(2*np.sqrt(1-q))+np.linalg.norm(es)/(2*np.sqrt(2)*(1-q))
    assert length<=boundL
    emit('GA2-Fisher-length',{'status':'floating-point quadrature diagnostic','length':length,'quad_error_estimate':err,'analytic_upper':boundL})
    emit('GA2-endpoint-versus-path',{'status':'exact closed-form counterexample','rows':[{'n':n,'M':1,'endpoint_affinity':1,'spherical_path_length':2*n} for n in [1,2,8,32]]})
    emit('GA2-U1-Gaussian-shift',{'status':'Gaussian conditional control, not Wilson result','alpha':'.25','rows':[{'e':e,'linear_mean_length':(.25**2)/(2*e),'endpoint_angle':float(mp.acos(mp.exp(-mp.mpf('.25')**4/(8*mp.mpf(str(e))**2))))} for e in [.1,.03,.01,.003]]})
    rows=[]
    for N,b in [(8,2),(12,3),(16,4)]:
        c0=lattice_cov(N,b,[0,0,0,0])
        c1=lattice_cov(N,b,[.5,.5,0,0])
        lam=la.eigvalsh(c1,c0,check_finite=True)
        assert min(lam)>0
        es=lam-1
        nlog=np.sum(.5*np.log1p(es/2)-.25*np.log1p(es))
        length,err=quad(lambda t:.5*np.sqrt(.5*np.sum((es/(1+t*es))**2)),0,1,epsabs=1e-12,epsrel=1e-12)
        rows.append({'N':N,'b':b,'alpha':b/N,'observations':b**4,'relative_op':float(max(abs(es))),'relative_HS':float(np.linalg.norm(es)),'affinity':float(np.exp(-nlog)),'spherical_covariance_path_length':length,'integration_error_estimate':err})
    emit('GA2-four-dimensional-free-scalar-restriction',{'status':'finite numerical diagnostic only; periodic zero mode deleted, two antiperiodic shifts; no gauge/toron/non-Gaussian fields','rows':rows})

def ga3():
    emit('GA3-joint-marginal-counterexample',{'status':'exact rational Pythagorean covariance family','rows':[{'n':n,'rho':str(F(n*n-1,n*n+1)),'each_marginal_affinity':1,'joint_affinity':str(F(2*n,n*n+1))} for n in [2,10,100]]})
    emit('GA3-prior-counterexample',{'status':'exact algebra: identical normalized class laws','rows':[{'r':str(F(1,n*n)),'normalized_local_affinity':1,'actual_common_affinity':str(F(2*n,n*n+1))} for n in [1,2,10,100,1000]]})
    # Exact rational distributions and common kernel; evaluate square roots at 80 digits.
    p=[F(1,4),F(3,4)]; q=[F(3,5),F(2,5)]
    K=[[F(1,3),F(2,3)],[F(4,5),F(1,5)]]
    A=sum(mp.sqrt(m(x*y)) for x,y in zip(p,q))
    Ajoint=sum(mp.sqrt(m(p[i]*q[i]*K[i][j]*K[i][j])) for i in range(2) for j in range(2))
    py=[sum(p[i]*K[i][j] for i in range(2)) for j in range(2)]
    qy=[sum(q[i]*K[i][j] for i in range(2)) for j in range(2)]
    Ay=sum(mp.sqrt(m(x*y)) for x,y in zip(py,qy))
    assert abs(A-Ajoint)<mp.mpf('1e-70') and Ay>=A
    emit('GA3-common-kernel',{'status':'80-digit evaluation of exact rational identity','boundary_affinity':str(A),'joint_affinity':str(Ajoint),'interior_affinity':str(Ay),'p_interior':[str(x) for x in py],'q_interior':[str(x) for x in qy]})
    # Disintegration with unequal conditional kernels.
    K0=[[F(1,4),F(3,4)],[F(2,3),F(1,3)]]
    K1=[[F(3,4),F(1,4)],[F(1,5),F(4,5)]]
    joint=sum(mp.sqrt(m(p[i]*q[i]*K0[i][j]*K1[i][j])) for i in range(2) for j in range(2))
    chain=sum(mp.sqrt(m(p[i]*q[i]))*sum(mp.sqrt(m(K0[i][j]*K1[i][j])) for j in range(2)) for i in range(2))
    assert abs(joint-chain)<mp.mpf('1e-70')
    emit('GA3-conditional-chain',{'status':'80-digit evaluation of exact rational identity','joint_affinity':str(joint),'disintegrated_affinity':str(chain)})

if __name__=='__main__':
    emit('provenance',{'baseline':'f9e888ab0687965b25f1b01fd4976a2c72aab90d','scope':'GA1--GA3 only; no actual Wilson numerical claim','python_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'numpy':np.__version__})
    ga1();ga2();ga3()
    print('ALL_CHECKS_PASSED')
