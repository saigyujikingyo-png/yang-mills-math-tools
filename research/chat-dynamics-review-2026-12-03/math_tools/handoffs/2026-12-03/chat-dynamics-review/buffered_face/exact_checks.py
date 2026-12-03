from fractions import Fraction as Q
import json
x=[Q(1,4),Q(1,2),Q(3,4)]
p=[Q(1)]*3
g=[Q(0),Q(1),Q(1,3)]
v=x
def dot(a,b,s):
    return sum((xx**s*aa*bb/Q(3) for xx,aa,bb in zip(x,a,b)), Q(0))
rows=[]
for s in (0,1,2):
    pp=dot(p,p,s);pg=dot(p,g,s);vp=dot(v,p,s)
    D=dot(v,v,s)-vp*vp/pp
    A=dot(v,g,s)-vp*pg/pp
    V=dot(g,g,s)-pg*pg/pp
    gain=A*A/V
    rows.append({"s":s,"target_norm_squared":str(dot(v,v,s)),"old_residual_squared":str(D),"new_gain_squared":str(gain),"gain_fraction":str(gain/D)})
assert [r["gain_fraction"] for r in rows]==["3/28","0","7/57"]
print(json.dumps({"scope":"Exact three-atom positive-spectrum counterexample only; no Wilson measurement or production chain.","rows":rows},indent=2))

