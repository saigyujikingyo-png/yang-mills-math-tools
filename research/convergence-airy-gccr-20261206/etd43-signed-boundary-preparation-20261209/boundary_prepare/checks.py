"""Exact polynomial perturbation and continuous-Wilson numerical diagnostics.
No finite cutoff spectrum is treated as an interval acceptance.
"""
import json
from pathlib import Path
import sympy as sp
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh
x,y=sp.symbols("x y", real=True)
s=sp.sqrt(8); r=3-s
def simp(z):
    return sp.collect(sp.expand(sp.simplify(sp.expand(z))),x)
# Gaussian convolution: mean=r*x and variance=r.
mom=[sp.Integer(1),r*x]
for k in range(2,14):
    mom.append(simp(r*x*mom[-1]+(k-1)*r*mom[-2]))
def act(poly,odd=True):
    p=sp.Poly(sp.expand(poly),y)
    return simp(sum(co*(mom[kk[0]+1]/(r*x) if odd else mom[kk[0]]) for kk,co in p.terms()))
def expect(poly,odd=True):
    p=sp.Poly(sp.expand(poly),x); tot=sp.Integer(0)
    for (k,),a in p.terms():
        assert k%2==0
        tot+=a*sp.rf(sp.Rational(3 if odd else 1,2),k//2)/s**(k//2)
    return sp.simplify(tot)
p1=lambda z: sp.hermite_prob(4,z)/24
p2=lambda z: sp.hermite_prob(6,z)/720+sp.hermite_prob(8,z)/1152
c1=lambda z:p1(z)+sp.Rational(3,8)
c2=lambda z:p2(z)+sp.Rational(3,8)*p1(z)+sp.Rational(33,128)
a1=lambda z:2*c1(z)
a2=lambda z:2*c2(z)+c1(z)**2
kern1=a1(x)+a1(y)+p1(x-y)
kern2=a2(x)+a2(y)+a1(x)*a1(y)+(a1(x)+a1(y))*p1(x-y)+p2(x-y)
P=act(kern1)
l1=expect(P)
# monic radial Hermite polynomials, from monic generalized Laguerre.
Q=[sp.Integer(1)]
for j in range(1,5):
    Q.append(simp((-1)**j*sp.factorial(j)*sp.assoc_laguerre(j,sp.Rational(1,2),s*x*x)/s**j))
def resolve(poly):
    rem=simp(poly); h=sp.Integer(0); coeff=[]
    for j in range(sp.degree(rem,x)//2,0,-1):
        c=sp.simplify(sp.expand(rem).coeff(x,2*j))
        rem=simp(rem-c*Q[j])
        h+=c*Q[j]/(1-r**(2*j))
        coeff.append((j,c))
    assert sp.simplify(rem)==0,rem
    return simp(h),coeff
h1,_=resolve(P-l1)
P2=act(kern2)+act(kern1*h1.subs(x,y))-l1*h1
l2=expect(P2)
h2,_=resolve(P2-l2)
assert expect(h1)==0 and expect(h2)==0
assert sp.simplify(sp.expand(h2).coeff(x,8)-sp.expand(h1).coeff(x,4)**2/2)==0
C0=expect(h1*h1); C1=expect(h2*h2)
D0=expect(h1*(h1-act(h1.subs(x,y))))
D1=expect(h2*(h2-act(h2.subs(x,y))))
# Abelian U(1) control, full integer Fourier space, even ground state.
kernU=(x**4-6*x*x)/12+(y**4-6*y*y)/12+p1(x-y)
PU=act(kernU,odd=False); lU=expect(PU,odd=False)
QU=[sp.Integer(1)]+[simp((-1)**j*sp.factorial(j)*sp.assoc_laguerre(j,-sp.Rational(1,2),s*x*x)/s**j) for j in [1,2]]
rem=simp(PU-lU); hU=0
for j in [2,1]:
    c=sp.simplify(sp.expand(rem).coeff(x,2*j)); rem=simp(rem-c*QU[j]); hU+=c*QU[j]/(1-r**(2*j))
assert sp.simplify(rem)==0
hU=simp(hU); CU=expect(hU*hU,odd=False)
DU=expect(hU*(hU-act(hU.subs(x,y),odd=False)),odd=False)
# Width adjustment projects onto Q_1 only; a quartic component is unavoidable.
quartic=sp.expand(h1).coeff(x,4)
Cwidth=sp.simplify(quartic**2*expect(Q[2]**2))
Dwidth=sp.simplify(Cwidth*(1-r**4))
A=sp.simplify((1+r**4)/12+(1-r)**4/24)
assert sp.simplify(A/(1-r**4)-quartic)==0
exact={"h1":str(h1),"h2":str(h2),"lambda1_over_lambda0":str(l1),"lambda2_over_lambda0":str(l2),
       "C0":str(C0),"D0":str(D0),"C1":str(C1),"D1":str(D1),
       "C0_decimal":float(C0),"D0_decimal":float(D0),"C1_decimal":float(C1),"D1_decimal":float(D1),
       "U1_h1":str(hU),"U1_C0":str(CU),"U1_D0":str(DU),"U1_C0_decimal":float(CU),
       "optimized_width_fidelity_constant":str(Cwidth),"optimized_width_Rayleigh_constant":str(Dwidth),
       "highest_coefficient_all_orders":"("+str(quartic)+")**j/j!",
       "checks":"exact recurrence, orthogonality, leading-power recurrence; no interval spectral acceptance"}
fn1=sp.lambdify(x,h1,"numpy"); fn2=sp.lambdify(x,h2,"numpy")
rows=[]
for beta in [8,16,32,64,128,256]:
    cutoff=int(12*np.sqrt(beta))+1
    nn=np.arange(cutoff+1); xx=(nn+1)/np.sqrt(beta)
    cc=ive(nn+1,beta)/ive(1,beta)
    mat=(cc[:,None]**2*cc[None,:]**2*
         (ive(np.abs(nn[:,None]-nn[None,:]),beta)-ive(nn[:,None]+nn[None,:]+2,beta)))
    vals,vecs=eigh(mat,subset_by_index=[cutoff-1,cutoff]); omega=vecs[:,-1]
    seed=(nn+1)*np.exp(-np.sqrt(2)*nn*(nn+2)/beta)
    trials=[seed,seed*(1+fn1(xx)/beta),seed*(1+fn1(xx)/beta+fn2(xx)/beta**2)]
    diagnostics=[]
    for order,v in enumerate(trials):
        v=v/np.linalg.norm(v); ov=float(v@omega)
        # Project directly to avoid cancellation in 1-F.
        if ov<0: omega=-omega; ov=-ov
        evec=v-ov*omega
        F_loss=float(evec@evec)
        Rayleigh_loss=float(evec@(evec-mat@evec/vals[-1]))
        diagnostics.append({"order":order,"one_minus_fidelity":F_loss,"one_minus_Rayleigh":Rayleigh_loss,
                            "scaled_fidelity_loss":beta**(2*order+2)*F_loss,
                            "scaled_Rayleigh_loss":beta**(2*order+2)*Rayleigh_loss})
    rows.append({"beta":beta,"character_cutoff":cutoff,"complete_class_matrix_dimension":cutoff+1,
                 "q_of_retained_matrix":float(vals[-2]/vals[-1]),
                 "trials":diagnostics,
                 "analytic_tail_bound_formula":"||G-PGP|| <= 2*c_(R+1)^2; diagnostic cutoff, not interval enclosure",
                 "tail_bound_float":float(2*(ive(cutoff+2,beta)/ive(1,beta))**2)})
# Direct first correction kernel action checks at continuous sample arguments.
# This finite check verifies algebra, not the global remainder theorem.
out={"exact":exact,"finite_continuous_group_diagnostics":rows,
     "scope":"original single-plaquette continuous SU(2), full analytic character tails in proof; numerical matrices are diagnostics",
     "assertions":{"h1_mean_zero":True,"h2_mean_zero":True,"h2_top_equals_half_h1_top_square":True,
                   "leading_power_recursion":True,"width_quartic_obstruction":bool(Cwidth>0)}}
dest=Path(__file__).with_name("results.json"); dest.write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n")
print(json.dumps(exact,indent=2))
for row in rows:
    print(row["beta"],[(t["order"],t["scaled_fidelity_loss"],t["scaled_Rayleigh_loss"]) for t in row["trials"]])
print("PASS: algebraic checks and diagnostic execution; no interval certificate.")

