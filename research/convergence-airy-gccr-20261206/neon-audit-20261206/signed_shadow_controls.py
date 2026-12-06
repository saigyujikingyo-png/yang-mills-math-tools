"""Exact obstruction controls for the proposed signed-shadow mass-gap step."""
import json
import sympy as s
import numpy as np
from scipy.linalg import expm,eigvalsh


def require(value,message):
    if not value:raise ArithmeticError(message)


def main():
    W=s.Matrix([[0,1,0,-1],[1,0,1,0],[0,1,0,1],[-1,0,1,0]])
    B=W.applyfunc(abs)
    require(W*W==2*s.eye(4),'signed four-cycle square')
    require(W.eigenvals()=={-s.sqrt(2):2,s.sqrt(2):2},'signed four-cycle eigenvalues')
    require(B.eigenvals()=={s.Integer(-2):1,s.Integer(0):2,s.Integer(2):1},'unsigned four-cycle eigenvalues')
    A3=-(s.ones(3)-s.eye(3))
    require(A3.eigenvals()=={s.Integer(-2):1,s.Integer(1):2},'antibalanced triangle')
    # Exact Perron-weighted energy and the path congestion bound on the four-cycle.
    f=s.Matrix(s.symbols('f0:4',real=True));h=s.ones(4,1)/2
    x=s.diag(*h)*f
    energy=sum(s.Rational(1,4)*(f[i]-W[i,j]*f[j])**2 for i in range(4) for j in range(i+1,4) if W[i,j])
    require(s.expand(2*(x.T*x)[0]-(x.T*W*x)[0]-energy)==0,'Perron weighted energy')
    require(2-s.sqrt(2)>s.Rational(1,4),'negative-cycle congestion lower bound')
    numeric=[];w=np.array(W,dtype=float);b=np.array(B,dtype=float)
    for eps in (0.,0.1,0.01,0.001):
        root=np.diag([1.,1.,1.,np.sqrt(1-eps)])
        true=eigvalsh(root@expm(w)@root);shadow=eigvalsh(root@expm(b)@root)
        numeric.append({'epsilon':eps,'absolute_top_ratio':float(true[-1]/shadow[-1]),'rho_true':float(true[-2]/true[-1]),'rho_shadow':float(shadow[-2]/shadow[-1]),'top_is_unique_numerically':bool(true[-1]-true[-2]>1e-12)})
    # A K localization invalidates carrying e^{-beta delta} through noncommuting K.
    root=np.diag([1.,0.001,0.001,0.001]);t=eigvalsh(root@expm(w)@root);q=eigvalsh(root@expm(b)@root)
    out={'exact_checks':{'signed_four_cycle_spectrum':['sqrt(2)','sqrt(2)','-sqrt(2)','-sqrt(2)'],'unsigned_spectrum':['2','0','0','-2'],'W_squared':'2 I','negative_cycle_product':'-1','pure_exponential_absolute_top_ratio':'exp[-beta(2-sqrt(2))]','pure_exponential_true_rho':'1','pure_exponential_shadow_rho':'exp(-2 beta)','antibalanced_triangle_rho':'2 = rho(abs(A)) despite a negative odd cycle','perron_energy_identity':True,'weighted_closed_walk_lower_bound':'delta >= 1/4 on this example'},
         'positive_electric_perturbation_diagnostics':numeric,
         'noncommuting_K_diagnostic':{'K_diagonal':[1.,1e-6,1e-6,1e-6],'actual_absolute_top_ratio':float(t[-1]/q[-1]),'unjustified_exp_minus_delta':float(np.exp(-(2-np.sqrt(2))))},
         'scope':'algebraic counterexamples to generic matrix implications; not claimed to be a Wilson lattice counterexample'}
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
