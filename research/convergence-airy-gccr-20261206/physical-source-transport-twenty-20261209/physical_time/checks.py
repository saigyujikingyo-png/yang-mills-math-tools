#!/usr/bin/env python3
"""Reproducible checks for T1--T5. Analytic limits are proved in the MD files.

No random Wilson sampling and no interval spectral certificate. The two-face
calculation compresses the exact Gauss magnetic multiplication matrix, uses
continuous SU(2) character coefficients, and reports two cutoff comparisons.
"""
from __future__ import annotations
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import functools
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path
import time
import mpmath as mp
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh, expm_multiply
from scipy.special import ive

OUT = Path(__file__).resolve().parent
COUNTS = {}
RESULT = {"status": "RUNNING", "scope": "exact finite identities and floating diagnostics; not an interval certificate or full4D spectrum"}
mp.mp.dps = 70


def passed(name, n):
    COUNTS[name] = n
    print(f"PASS {name}: {n}", flush=True)


def eps(beta, t):
    return min(1., 10/(3*math.e*beta)+25/(12*math.e**2*t*beta**2)
               +5/(16*math.e*beta**2)+2*math.exp(-2*t*beta**2/7))


@functools.lru_cache(None)
def d_exact(beta_s, n):
    beta=mp.mpf(beta_s)
    return -mp.log(mp.besseli(n+1,beta)/mp.besseli(1,beta))


def check_bessel():
    count=0; min_slack=mp.inf
    ns=list(range(1,25))+[32,48,64,96,128,192,256,512]
    for bs in ["0.125","0.5","1","2","8","32","128","1024"]:
        b=mp.mpf(bs)
        for n in ns:
            c=n*(n+2); d=d_exact(bs,n)
            lo=sum(mp.asinh((mp.mpf(j)+mp.mpf('.5'))/b) for j in range(1,n+1))
            hi=sum(mp.log((mp.mpf(j)+mp.mpf('.5')+mp.sqrt(b*b+(mp.mpf(j)+mp.mpf('1.5'))**2))/b) for j in range(1,n+1))
            assert lo-mp.mpf('1e-60') <= d <= hi+mp.mpf('1e-60')
            assert d-c/(2*b) >= -mp.mpf(c)*(2*c+3)/(48*b**3)-mp.mpf('1e-60')
            assert d-c/(2*b) <= mp.mpf(n)*(n+3)/(2*b*b)+mp.mpf('1e-60')
            assert d >= c/(2*(b+n+mp.mpf('.5')))-mp.mpf('1e-60')
            min_slack=min(min_slack,d-lo,hi-d)
            count+=1
    # Independent exact polynomial sums, without special functions.
    for n in range(1,129):
        c=n*(n+2)
        assert sum((F(2*j+1,2))**3 for j in range(1,n+1)) == F(c*(2*c+3),8)
        assert F(n*(n+3)) <= F(4*c,3)
    RESULT['bessel_min_barrier_slack']=mp.nstr(min_slack,20)
    RESULT['fixed_beta_high_order_obstruction']=[
        {'beta':8,'n':n,'d_over_C_over_2beta':mp.nstr(d_exact('8',n)/(mp.mpf(n*(n+2))/16),18)}
        for n in [8,32,128,512,2048]]
    passed('all_spin_Bessel_70digit_cases',count)
    passed('exact_Casimir_sum_identities',128)


def check_joint_power():
    rng=np.random.default_rng(932017)
    max_ratio=0.; count=0
    for beta in [1,2,4,8,16,32,64,128]:
        for b in [1,3,12,64,256]:
            for nsteps in [1,2,max(1,beta//2),2*beta]:
                t=nsteps/(2*beta)
                for scheme in range(3):
                    if scheme==0: labels=rng.integers(0,4,size=b)
                    elif scheme==1: labels=np.zeros(b,dtype=int);labels[0]=int(beta+3)
                    else:
                        labels=np.zeros(b,dtype=int)
                        labels[:min(b,3)]=rng.integers(0,max(2,math.ceil(3*math.sqrt(beta))),size=min(b,3))
                    logw=sum(float(d_exact(str(beta),int(n))) for n in labels if n)
                    c=sum(int(n)*(int(n)+2) for n in labels)
                    difference=abs(math.exp(-nsteps*logw)-math.exp(-t*c))
                    bound=eps(beta,t)
                    assert difference <= bound+2e-15
                    max_ratio=max(max_ratio,difference/max(bound,1e-300))
                    count+=1
    RESULT['joint_power_max_error_to_bound']=max_ratio
    passed('complete_joint_label_power_cases',count)


def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def matadd(A,B):
    return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]


def matpow(A,n):
    R=[[F(int(i==j)) for j in range(len(A))] for i in range(len(A))]
    for _ in range(n):R=matmul(R,A)
    return R


def check_run_expansion():
    # Exact rational noncommuting K and M; enumerate the full occupied-slot sum.
    K=[[F(3,4),F(1,8)],[F(1,8),F(1,2)]]
    I=[[F(1),F(0)],[F(0),F(1)]]
    count=0
    for den in range(3,11):
        M=[[F(den-1,den),F(0)],[F(0),F(den-2,den)]]
        M2=matmul(M,M);W=matadd(M2,[[-x for x in row] for row in I])
        A=matmul(matmul(M,K),M)
        for n in range(1,8):
            total=[[F(0),F(0)],[F(0),F(0)]]
            for bits in itertools.product([0,1],repeat=n-1):
                term=K
                for bit in bits:term=matmul(matmul(term,W if bit else I),K)
                total=matadd(total,matmul(matmul(M,term),M))
            assert total==matpow(A,n)
            count+=1
    passed('exact_noncommuting_run_expansions',count)


def magnetic_gram(beta_s,R):
    # Integral chi_i chi_j exp[beta_s(cos(theta)-1)] dHaar, via exact fusion.
    if beta_s==0:return np.eye(R+1)
    f=2*(np.arange(2*R+1)+1)*ive(np.arange(2*R+1)+1,beta_s)/beta_s
    pref=[np.concatenate(([0.],np.cumsum(f[k::2]))) for k in (0,1)]
    B=np.empty((R+1,R+1))
    for i in range(R+1):
        for j in range(R+1):
            a=abs(i-j);z=i+j;k=a%2
            B[i,j]=pref[k][(z-k)//2+1]-pref[k][(a-k)//2]
    return B


def square_spectrum(beta_t,beta_s,R):
    n=np.arange(R+1)
    c=ive(n+1,beta_t)/ive(1,beta_t)
    sk=c*c
    B=sk[:,None]*magnetic_gram(beta_s,R)*sk[None,:]
    return la.eigvalsh(B,subset_by_index=[R-2,R])[::-1]


def check_anisotropic():
    kappa=.2; v=.5; R=180; t=1.
    n=np.arange(R+1)
    H=np.diag(4*kappa*n*(n+2)+v)
    H+=np.diag(np.full(R,-v/2),1)+np.diag(np.full(R,-v/2),-1)
    lam=la.eigvalsh(H,subset_by_index=[0,2]); qh=math.exp(-(lam[1]-lam[0])*t)
    rows=[]
    for N in [8,16,32,64,128,256]:
        h=t/N; bt=1/(2*kappa*h);bs=h*v
        w=square_spectrum(bt,bs,R)
        q=float((w[1]/w[0])**N)
        B=2*v;L=2*v;MD=12*v
        delta=eps(bt,1/(2*bt))
        err=delta*(1+t*B)*math.exp(t*B)+t*(kappa*MD*h+(7/3)*math.sqrt(2*kappa/math.e)*L*math.sqrt(h))
        normalized=2*math.exp(t*v)*err
        assert abs(q-qh) <= normalized+5e-12
        rows.append({'N':N,'beta_temporal':bt,'beta_spatial':bs,'ratio_at_t1':q,'Hamiltonian_ratio':qh,'absolute_difference':abs(q-qh),'analytic_normalized_error':normalized})
    assert rows[-1]['absolute_difference']<rows[0]['absolute_difference']
    RESULT['actual_square_anisotropic_diagnostic']=rows
    passed('actual_square_anisotropic_spectral_cases',len(rows))


def check_square_limit():
    r=3-2*math.sqrt(2);limit=r*r;g=r**1.5
    rows=[]
    for b in [4,8,16,32,64,128,256]:
        R=math.ceil(10*math.sqrt(b)+20)
        w=square_spectrum(b,b,R);w2=square_spectrum(b,b,R+10)
        disc=float(np.max(abs(w-w2)))
        assert disc<2e-11
        rows.append({'beta':b,'R':R,'top_scaled':float(w[0]),'ratio':float(w[1]/w[0]),'limit':limit,'ground_limit':g,'R_plus10_difference':disc})
    assert abs(rows[-1]['ratio']-limit)<abs(rows[0]['ratio']-limit)
    RESULT['actual_square_isotropic_diagnostic']=rows
    passed('actual_square_isotropic_two_cutoff_cases',len(rows))


def triangle(a,b,c):
    return (a+b+c)%2==0 and abs(a-b)<=c<=a+b


@functools.lru_cache(None)
def delta_sq(a,b,c):
    if not triangle(a,b,c):return F(0)
    x,y,z=(a+b-c)//2,(a-b+c)//2,(-a+b+c)//2
    return F(math.factorial(x)*math.factorial(y)*math.factorial(z),math.factorial((a+b+c)//2+1))


@functools.lru_cache(None)
def sixj_squared(a,b,c,d,e,f):
    # Doubled integer spins; Racah sum, computed as an exact rational square.
    ds=delta_sq(a,b,c)*delta_sq(a,e,f)*delta_sq(d,b,f)*delta_sq(d,e,c)
    if not ds:return F(0)
    alpha=[(a+b+c)//2,(a+e+f)//2,(d+b+f)//2,(d+e+c)//2]
    omega=[(a+b+d+e)//2,(a+c+d+f)//2,(b+c+e+f)//2]
    total=F(0)
    for z in range(max(alpha),min(omega)+1):
        den=math.prod(math.factorial(z-q) for q in alpha)*math.prod(math.factorial(q-z) for q in omega)
        total+=F((-1)**z*math.factorial(z+1),den)
    return ds*total*total


def theta_magnetic(R):
    states=[(n,m,l) for n in range(R+1) for m in range(R+1) for l in range(abs(n-m),n+m+1,2)]
    index={s:i for i,s in enumerate(states)}
    rows=[];cols=[];vals=[]
    for i,(n,m,l) in enumerate(states):
        for which in (0,1):
            a,b=(n,m) if which==0 else (m,n)
            ap=a+1
            if ap>R:continue
            for lp in [l-1,l+1]:
                ns=(ap,b,lp) if which==0 else (b,ap,lp)
                j=index.get(ns)
                if j is None:continue
                q=sixj_squared(a,b,l,lp,1,ap)
                coeff=.5*math.sqrt((a+1)*(ap+1)*(l+1)*(lp+1))*float(q)
                assert coeff>=0
                rows.extend([i,j]);cols.extend([j,i]);vals.extend([coeff,coeff])
    C=sp.csr_matrix((vals,(rows,cols)),shape=(len(states),len(states)))
    assert (C-C.T).nnz==0
    return np.asarray(states,dtype=int),C


def theta_spectrum(beta,R):
    states,C=theta_magnetic(R)
    n,m,l=states.T
    c=ive(np.arange(2*R+1)+1,beta)/ive(1,beta)
    sk=np.sqrt(c[n]**3*c[m]**3*c[l])
    Q=(beta*(C-2*sp.eye(len(states),format='csr'))).tocsr()
    def mv(x):return sk*expm_multiply(Q,sk*np.asarray(x).reshape(-1),traceA=-2*beta*len(states))
    op=LinearOperator((len(states),len(states)),matvec=mv,rmatvec=mv,dtype=float)
    w=eigsh(op,k=3,which='LA',tol=2e-11,maxiter=1000,v0=np.exp(-.05*np.sum(states*states,axis=1)),return_eigenvectors=False)
    return np.sort(w)[::-1],len(states)


def check_racah_and_covariance():
    from sympy.physics.wigner import wigner_6j
    import sympy as sy
    count=0
    for n in range(7):
        for m in range(7):
            for l in range(abs(n-m),n+m+1,2):
                for lp in [l-1,l+1]:
                    if not triangle(n+1,m,lp):continue
                    exact=wigner_6j(sy.Rational(n,2),sy.Rational(m,2),sy.Rational(l,2),sy.Rational(lp,2),sy.Rational(1,2),sy.Rational(n+1,2))**2
                    ours=sixj_squared(n,m,l,lp,1,n+1)
                    assert sy.Rational(ours.numerator,ours.denominator)==exact
                    count+=1
    # Actual cycle-edge incidence yields shared covariance, not independence.
    # Rows are the two loop currents on the seven original graph edges.
    B=[[1,1,1,1,0,0,0],[0,0,0,1,1,1,1]]
    sigma=matmul([[F(x) for x in row] for row in B],[[F(B[j][i]) for j in range(2)] for i in range(7)])
    assert sigma==[[F(4),F(1)],[F(1),F(4)]]
    assert sigma[0][0]*sigma[1][1]-sigma[0][1]**2==15
    x=sy.symbols('x');r3=(5-sy.sqrt(21))/2;r4=3-2*sy.sqrt(2);r5=(7-3*sy.sqrt(5))/2
    for sig,r in [(3,r3),(4,r4),(5,r5)]:
        assert sy.simplify(r*r-(sig+2)*r+1)==0
        assert sy.simplify(2/(sig+2+sy.sqrt(sig*(sig+4)))-r)==0
    assert sy.simplify(r3*r3-(23-5*sy.sqrt(21))/2)==0
    assert sy.simplify(r4*r4-(17-12*sy.sqrt(2)))==0
    RESULT['mehler_exact_limits']={'SU2_square':float(r4*r4),'SU2_two_face':float(r3*r3),'U1_square':float(r4),'U1_two_face':float(r3),'shared_covariance':[[4,1],[1,4]]}
    passed('exact_rational_Racah_squared_checks',count)
    passed('exact_shared_covariance_and_Mehler_identities',10)


def check_theta_limit():
    lim=(23-5*math.sqrt(21))/2
    ground=(((5-math.sqrt(21))/2)*((7-3*math.sqrt(5))/2))**1.5
    rows=[]
    for beta,R in [(4,10),(8,12),(16,16),(32,22),(64,30)]:
        start=time.monotonic()
        w,size=theta_spectrum(beta,R)
        w2,size2=theta_spectrum(beta,R+2)
        discrepancy=float(np.max(abs(w-w2)))
        assert discrepancy<2e-7
        q=float(w2[1]/w2[0])
        rows.append({'beta':beta,'R':R,'states':size,'R_plus2_states':size2,'top_scaled':float(w2[0]),'ratio':q,'limit':lim,'ground_limit':ground,'R_plus2_eigenvalue_difference':discrepancy,'seconds':time.monotonic()-start})
        print(f"theta beta={beta}, states={size2}, ratio={q:.12g}, cutoff_difference={discrepancy:.3g}",flush=True)
    # Previously reported ETD36 beta=4 value is only an independent regression number.
    assert abs(rows[0]['ratio']-.0458967073)<2e-8
    assert abs(rows[-1]['ratio']-lim)<abs(rows[0]['ratio']-lim)
    RESULT['actual_connected_two_face_isotropic_diagnostic']=rows
    passed('actual_connected_two_face_two_cutoff_cases',len(rows))


def main():
    start=time.monotonic()
    check_bessel();check_joint_power();check_run_expansion()
    check_anisotropic();check_square_limit();check_racah_and_covariance();check_theta_limit()
    RESULT.update(status='PASS',counts=COUNTS,elapsed_seconds=time.monotonic()-start,
                  limitations=['Finite floating spectral checks are not interval enclosures.',
                  'Two-face diagnostics use a finite magnetic multiplication compression and a kinetic representation cutoff; the analytic T5 limit is proved independently.',
                  'No full periodic4D Wilson spectrum, Gibbs sampling, Lean or external review.'])
    (OUT/'checks.json').write_text(json.dumps(RESULT,indent=2)+'\n')
    print(json.dumps({'status':RESULT['status'],'counts':COUNTS,'elapsed_seconds':RESULT['elapsed_seconds']},indent=2),flush=True)

if __name__=='__main__':main()
