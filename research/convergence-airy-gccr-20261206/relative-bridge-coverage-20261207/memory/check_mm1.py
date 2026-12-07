import json
import sympy as s

def swap(i,j):
    M=s.zeros(8)
    for n in range(8):
        a=[(n>>k)&1 for k in range(3)]
        a[i],a[j]=a[j],a[i]
        m=sum(v<<k for k,v in enumerate(a))
        M[m,n]=1
    return M
I=s.eye(8); P=swap(0,1); Q=swap(1,2)
C12=4*(I+P); C23=4*(I+Q)
D=C12*C23-C23*C12
assert D.T==-D
assert dict((-D*D).eigenvals())=={s.Integer(768):4,s.Integer(0):4}
A=(3*I-P)/4; B=(3*I-Q)/4
K=A*B-B*A
assert K==(P*Q-Q*P)/16
assert dict((-K*K).eigenvals())=={s.Rational(3,256):4,s.Integer(0):4}
assert dict(A.eigenvals())=={s.Integer(1):2,s.Rational(1,2):6}
assert dict(B.eigenvals())=={s.Integer(1):2,s.Rational(1,2):6}
result={'normalization':'SU2 unit S3, generator Delta/2, C_d=d^2-1',
'fundamental_tensor_dimension':8,'casimir_commutator_norm_squared':'768','heat_time':'log(2)/4',
'heat_commutator_norm_squared':'3/256','heat_intertwining_error_sum_lower_bound':'sqrt(3)/32',
'checks':'exact SymPy rational matrices; symbolic spectral multiplicities',
'evidence':'EXACT-FINITE-CERTIFICATE for diagnostic, all-spin descent theorem analytic'}
print(json.dumps(result,indent=2))
