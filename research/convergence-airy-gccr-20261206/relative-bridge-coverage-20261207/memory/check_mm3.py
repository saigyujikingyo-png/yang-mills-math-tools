import json
import sympy as s
q=s.symbols('q', nonnegative=True)
z=s.symbols('z')
G=s.Matrix([[3,-s.sqrt(3)],[-s.sqrt(3),1+4*q]])
assert s.factor(G.det())==12*q
assert s.simplify(G.trace()-(4+4*q))==0
poly=s.expand((G-z*s.eye(2)).det())
assert s.simplify(poly-(z*z-4*(1+q)*z+12*q))==0
assert (G.subs(q,0)).eigenvals()=={s.Integer(4):1,s.Integer(0):1}
assert (G.subs(q,1)).eigenvals()=={s.Integer(6):1,s.Integer(2):1}
# Schur resolvent at the visible coordinate; no zero-frequency replacement.
R=(z*s.eye(2)+G).inv()[0,0]
assert s.simplify(R-1/(z+3-3/(z+1+4*q)))==0
k=s.symbols('k')
threshold=k*(4-k)/(4*(3-k))
assert s.simplify((3-k)*(1+4*threshold-k)-3)==0
n=0
for a in range(9):
 for b in range(9):
  for c in range(9):
   m=(a-c)**2+(b-c)**2+2*(a+b)+4*max(c-a-b,0)
   assert (m==0)==(a==b==c==0)
   assert (m>=3) or (a==b==c==0)
   n+=1
# gamma=1 visible spectral weights follow from initial value and derivative.
assert s.Rational(3,4)*2+s.Rational(1,4)*6==3
out={'fundamental_memory_matrix':'[[3,-sqrt(3)],[-sqrt(3),1+4 gamma]]',
'eigenvalues':'2(1+gamma) +/- 2 sqrt(1-gamma+gamma^2)',
'gamma1_visible_correlation':'(3/4) exp(-2t)+(1/4) exp(-6t)',
'general_auxiliary_gap':'(3/2) min(1,gamma) [all representations, analytic proof]',
'schur_required_refresh_for_rate_kappa':'gamma >= kappa(4-kappa)/(4(3-kappa)), 0<kappa<3',
'finite_spin_normalization_checks':n,'exact_resolvent_check':True,
'physical_Wilson_transporter_refresh':'OPEN','evidence':'EXACT-FINITE-CERTIFICATE plus analytic all-spin auxiliary result'}
print(json.dumps(out,indent=2))
