import json
import sympy as s
I=s.I; id2=s.eye(2); id4=s.eye(4)
sx=s.Matrix([[0,1],[1,0]]); sy=s.Matrix([[0,-I],[I,0]]); sz=s.diag(1,-1)
v=s.Matrix([0,1,-1,0])/s.sqrt(2); P=v*v.H
assert P*P==P
frames=[id2,I*sx,I*sy,I*sz]
Ps=[]
for r in frames:
 u=s.kronecker_product(id2,r); Ps.append(s.simplify(u*P*u.H))
assert sum(Ps,s.zeros(4))/4==id4/4
x=s.Rational(1,2)
Ks=[x*id4+(1-x)*p for p in Ps]
A=sum(Ks,s.zeros(4))/4
A2=sum([k*k for k in Ks],s.zeros(4))/4
assert A==s.Rational(5,8)*id4
assert A2==s.Rational(7,16)*id4
assert A2-A*A==s.Rational(3,64)*id4
out={'fundamental_dimension':4,'clock':'log(2)/4','one_step_average':'5/8',
'same_frame_two_step':'7/16','resampled_frame_two_step':'25/64','positive_memory_defect':'3/64',
'fixed_frame_long_time_limit':'1/4','independently_resampled_limit':'0',
'proof_scope':'Haar relative frame analytic; four Pauli frames exactly integrate this fundamental block only',
'evidence':'EXACT-FINITE-CERTIFICATE, not Wilson sampling'}
print(json.dumps(out,indent=2))
