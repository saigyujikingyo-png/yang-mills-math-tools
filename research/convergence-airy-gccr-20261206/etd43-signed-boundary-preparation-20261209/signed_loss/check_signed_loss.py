#!/usr/bin/env python3
"""Exact algebra and continuous cold-Gaussian diagnostics for SL1--SL3.

This does not sample a four-dimensional Wilson Gibbs law, certify a target
physical spectrum, or replace the analytic actual-Wilson cold-limit proof.
The actual models, limit order and source measures are specified in the cards.
"""
from __future__ import annotations
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import comb, exp, log, pi, sqrt
import hashlib
import json
import platform
import numpy as np
import scipy
from scipy.fft import idstn
from numpy.polynomial.hermite_e import hermegauss

HERE=Path(__file__).resolve().parent
rng=np.random.default_rng(430912)
results={"status":"PASS","scope":"exact algebra plus continuous cold-Gaussian diagnostics; no 4D Wilson Gibbs or target spectrum",
         "versions":{"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__},
         "seed":430912}

def rounded(x):
    return float(f"{float(x):.12g}")
def rat(x):
    return f"{x.numerator}/{x.denominator}"

# 1. Exact finite spectral-support algebra only; not a physical SU2 substitution.
# The local four-state positive circulant kernel has Fourier multipliers
# 1,1/2,1/4,1/2. Pointwise root density is at most9/4.
lam=[F(1),F(1,2),F(1,4),F(1,2)]
q=F(1,2); kappa=sum(lam); B=kappa-1
spectral=[]
total_vectors=0
for M in range(1,7):
    for theta in [F(1,4),F(1,16),F(1,64)]:
        d=max(j for j in range(M+1) if q**j>=theta)
        count=0
        for inds in product(range(4),repeat=M):
            t=F(1)
            for i in inds:t*=lam[i]
            j=sum(i!=0 for i in inds)
            # A commuting positive contraction as a genuine algebraic guard;
            # it is not described as a Wilson bridge or a Gauss operator.
            gamma=F(1,1+(sum(inds)%3))
            p=t*gamma
            if j and p>=theta:
                assert j<=d
                assert t*t>=theta*theta
                count+=1
            total_vectors+=1
        diagonal_bound=sum(F(comb(M,j))*B**j for j in range(1,d+1))/theta**2
        # Fourier basis has |phi(x)|=1 at every point, so full window
        # diagonal is exactly the number of selected modes.
        assert F(count)<=diagonal_bound
        spectral.append({"M":M,"theta":rat(theta),"d":d,
                         "complete_diagonal":count,"upper":rat(diagonal_bound)})
results["SL1_exact_spectral_algebra"]={"cases":len(spectral),"vectors_checked":total_vectors,
    "physical_scope":"finite commuting-operator algebra, not a Wilson model","cases_data":spectral}

# 2. Exact chi-square and concentration constants.
chi_mom=[F(1)]
for j in range(1,5):chi_mom.append(chi_mom[-1]*(3+2*(j-1)))
central2=sum(F(comb(2,j))*(-3)**(2-j)*chi_mom[j] for j in range(3))
central4=sum(F(comb(4,j))*(-3)**(4-j)*chi_mom[j] for j in range(5))
f2=central2/6;f4=central4/36
J4=(2*f4+6*f2*f2)/4
assert f2==1 and f4==7 and J4==5
eta=F(195,512)
assert 6*eta*eta<1
assert 4*(12+12+2*9)==168
assert 168*6==1008 and 1008*5==5040
results["exact_source_and_concentration_constants"]={
    "f_second":rat(f2),"f_fourth":rat(f4),"J_fourth":rat(J4),
    "eta_threshold":rat(eta),"eta_squared_below_m_squared":rat(F(1,6)-eta**2),
    "eta_second_constant":168,"unweighted_chebyshev_constant":1008,
    "source_weighted_squared_constant":5040}

# 3. An explicit rational consequence of the conservative SL2 bound.
# e>8/3 implies log(4096*10^48)<144, so R(10^-24)<24.
assert F(8,3)**144>4096*10**48
Cnet=7077888
Bsmall=F(3*Cnet,2)*24**5/F(10**36)+F(1,10**48)
eps=F(3,10**11)
assert 5*Bsmall<eps**2
results["SL2_exact_smallball_constant_accept"]={
    "delta":"1/1000000000000000000000000","source_bad_bound":"3/100000000000",
    "B_upper":rat(Bsmall),"positive_squared_margin":rat(eps**2-5*Bsmall),
    "scope":"exact check of analytic Gaussian bound constants, no finite-beta Wilson rate"}

# 4. Continuous Gaussian integrals; five nodes integrate all degrees used.
nodes,weights=hermegauss(5)
weights=weights/sqrt(2*pi)
triples=np.array(list(product(range(5),repeat=3)))
coords=nodes[triples]
ww=np.prod(weights[triples],axis=1)
ff=(np.sum(coords*coords,axis=1)-3)/sqrt(6)
ints={"mean":ww@ff,"second":ww@(ff**2),"fourth":ww@(ff**4)}
pair=(ff[:,None]-ff[None,:])/sqrt(2)
jfour=np.einsum("i,j,ij->",ww,ww,pair**4)
errors=[abs(ints["mean"]),abs(ints["second"]-1),abs(ints["fourth"]-7),abs(jfour-5)]
assert max(errors)<5e-13
results["continuous_source_quadrature"]={
    "one_copy_nodes":125,"two_copy_nodes":15625,
    "mean":rounded(ints["mean"]),"second":rounded(ints["second"]),
    "fourth":rounded(ints["fourth"]),"J_fourth":rounded(jfour),
    "max_absolute_error":rounded(max(errors))}

# 5. Complete cold covariance, all original planar shared-edge modes.
m=1/sqrt(6)
analytic=[]
for L in [3,4,8,16,32,64,128,256,512]:
    ell=L+1
    j=np.arange(1,L+1)
    d1=4*np.sin(pi*j/(2*ell))**2
    mu=d1[:,None]+d1[None,:]
    sig=np.sqrt(mu/(mu+4))
    # normalized sine eigenfunctions on four nonadjacent original faces.
    coords4=[(1,1),(1,3),(3,1),(3,3)]
    vv=[]
    for u,v in coords4:
        vv.append((2/ell*np.sin(pi*u*j/ell)[:,None]*np.sin(pi*v*j/ell)[None,:]).reshape(-1))
    V=np.stack(vv)
    Sigma4=(V*sig.reshape(-1))@V.T
    eig=np.linalg.eigvalsh(Sigma4)
    assert eig[0]>=m-3e-12 and eig[-1]<=1+3e-12
    assert np.max(np.abs((V*mu.reshape(-1))@V.T-4*np.eye(4)))<2e-11
    c=float(np.mean(sig));Q=float(np.sum(sig*sig)/(L*L)**2)
    assert c>=m and Q<=1/(L*L)+1e-15
    omega=2*np.arcsinh(sqrt(float(mu[0,0]))/2)
    N=max(1,int(sqrt(L)))
    loss=-np.expm1(-4*N*omega)
    upper=4*sqrt(2)*pi*N/ell
    assert loss<=upper+1e-14
    bad=min(1,sqrt(5040)/L,6*sqrt(10)*exp(-(L*L)/8192))
    analytic.append({"L":L,"M":L*L,"local_covariance_min":rounded(eig[0]),
       "c_L":rounded(c),"trace_square_over_M2":rounded(Q),
       "physical_first_ratio_cold":rounded(exp(-2*omega)),
       "N":N,"total_signed_loss_cold":rounded(loss),
       "loss_upper":rounded(upper),"all_face_source_bad_upper":rounded(bad)})
results["all_mode_planar_analytic_diagnostics"]=analytic

# 6. Continuous cold-Gaussian draws used only to test deterministic 3x3 bounds.
# DST is the complete original planar sine transform, no spatial independence
# is introduced. Each row has all three colors and their same actual cold
# covariance. The soft source and frame use the same draw.
diag=[]
pointwise=0
for L in [8,16,32,64,128]:
    j=np.arange(1,L+1)
    d=4*np.sin(pi*j/(2*(L+1)))**2
    mu=d[:,None]+d[None,:]
    sig=np.sqrt(mu/(mu+4))
    c=float(np.mean(sig))
    weights_sum=bad_weight=0.
    eta2=[]
    count=64
    for _ in range(count):
        z1=rng.normal(size=(L,L,3)); z2=rng.normal(size=(L,L,3))
        X=idstn(z1*np.sqrt(sig)[...,None],type=1,axes=(0,1),norm="ortho").reshape(-1,3)
        Y=idstn(z2*np.sqrt(sig)[...,None],type=1,axes=(0,1),norm="ortho").reshape(-1,3)
        SX=X.T@X/(L*L); SY=Y.T@Y/(L*L); H=X.T@Y/(L*L)
        eta=float(np.linalg.norm(SX-c*np.eye(3),2)+np.linalg.norm(SY-c*np.eye(3),2)+2*np.linalg.norm(H,2))
        eta2.append(eta*eta)
        lower=16*c-8*eta
        source=(np.sum(z1[0,0]**2)-np.sum(z2[0,0]**2))/sqrt(12)
        weights_sum+=source*source
        bad_weight+=source*source*(lower<=8*m)
        for _trial in range(8):
            quat=rng.normal(size=4);quat/=np.linalg.norm(quat)
            w,x,y,z=quat
            O=np.array([[1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],
                        [2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],
                        [2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)]])
            n=rng.normal(size=3);n/=np.linalg.norm(n)
            # All-face functional via its exact retained3x3 matrices.
            S=SX+O@SY@O.T-H@O.T-O@H.T
            trial=4*(np.trace(S)-n@S@n)
            assert abs(trial-16*c)<=8*eta+2e-11
            pointwise+=1
    diag.append({"L":L,"draws":count,"source_norm_empirical":rounded(weights_sum/count),
                 "source_bad_using_proved_pointwise_lower_empirical":rounded(bad_weight/weights_sum),
                 "eta_squared_empirical":rounded(np.mean(eta2)),
                 "analytic_eta_squared_upper":rounded(168/(L*L))})
results["continuous_cold_Gaussian_diagnostics"]={
    "scope":"finite draws from the explicit cold Gaussian; not actual Wilson Gibbs samples; no confidence claim",
    "pointwise_matrix_checks":pointwise,"data":diag}

results["script_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
output=json.dumps(results,indent=2,sort_keys=True)+"\n"
(HERE/"RESULTS.json").write_text(output)
lines=["SL43 signed-loss checks: PASS",
       f"Exact spectral-algebra cases: {len(spectral)}; vectors: {total_vectors}",
       "Exact source moments: 1,7,5; concentration constants168,1008,5040: PASS",
       "Exact SL2 conservative small-ball constant: PASS",
       f"Continuous quadrature max absolute error: {max(errors):.3e}",
       f"Complete planar covariance diagnostics: {len(analytic)} sizes",
       f"Continuous cold-Gaussian deterministic matrix checks: {pointwise}",
       "Scope: no 4D Wilson Gibbs sampling; no target physical interval spectrum; no Lean."]
logtext="\n".join(lines)+"\n"
(HERE/"EXECUTION.log").write_text(logtext)
print(logtext,end="")

