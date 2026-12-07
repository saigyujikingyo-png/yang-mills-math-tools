#!/usr/bin/env python3
"""Zero-cycle rational guard audit; not a new positive-prefix certificate."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,math
records=[]
def ck(name,condition,detail):
    assert condition,name
    records.append({"name":name,"pass":True,"detail":str(detail)})
def exp_lower(x,n):
    return sum((x**k/F(math.factorial(k)) for k in range(n+1)),F(0))
ck("delta_decreases_beta_ge_1",F(3)-F(59,5)<0,F(3)-F(59,5))
ck("delta_beta1_lt_quarter",exp_lower(F(59,5),40)>16*19**3,"Taylor through degree40 >16*19^3")
z=F(1,46)
ck("all_image_relative_tail_lt_one",10*z/(1-z)**2<1,10*z/(1-z)**2)
ck("heat_bound_increases_to_t1",F(9,16)-F(3,10)>0,F(9,16)-F(3,10))
ck("sqrt5_upper",F(9,4)**2>5,F(9,4)**2)
ck("sqrt2_lower",F(7,5)**2<2,F(7,5)**2)
C=F(110,49)*F(45,4)*F(10,9)*F(4,3)
ck("transfer_constant_lt40",C<40,C)
ck("transfer_exponent",F(45,16)-2==F(13,16),F(45,16)-2)
ck("m_prime_decreases_beta_ge16",F(2,16)-F(13,16)<0,F(2,16)-F(13,16))
ck("m_prime_beta16_lt_one_over40",exp_lower(F(13),40)>40*40*16**2,"Taylor through degree40 >409600")
ck("prefix_vs_four_volume_exponent",F(59,5)*F(11,30)>4,F(59,5)*F(11,30))
ck("odds_normalization",2*F(7,13)==F(14,13),"L=2 ell_R20; tanh(L/2)=tanh(ell_R20)")
R=F(32,40**16)
ck("finite_4cubed_stack_union",R<F(1,10**23),R)
out={"scope":"zero-cycle conditional R20/SC5 reconciliation; not independent prefix proof", "frozen_concurrent_head":"fa428744e56e42daf8bcb8dbf273ee6b48ad1ffc", "exact_guard_count":len(records),"guards":records,"checked_source_sha256":hashlib.sha256((Path(__file__).parent/'ETD19-RESOLUTION-CONTINUATION.readonly.md').read_bytes()).hexdigest()}
target=Path(__file__).parent/'R20-TRANSFER-CHECKS.json'
target.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
