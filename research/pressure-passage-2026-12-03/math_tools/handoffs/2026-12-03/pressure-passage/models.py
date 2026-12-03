"""Finite rational examples. The symmetric positive matrices are tests, not Wilson fields."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt, acos
import json
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def fourth(m):
    n=sum(dot(row,row) for row in m)
    return Q(sum(dot(x,y)**2 for x in m for y in m),n*n)
def triple(n,t):
    a=[[Q(1) if i==j else t for j in range(n)] for i in range(n)]
    norm=dot(a[0],a[0]);kbad=Q(0);res=Q(0);a3=Q(0);p=Q(0);sq=Q(0)
    for y,z in product(range(n),repeat=2):
        k=dot(a[y],a[z])/norm
        d=g2=w=Q(0)
        for x in range(n):
            m=a[x][y]**2;v=a[x][z]**2
            b=(m-v)/(m+v);weight=(m+v)/(2*norm)
            d+=weight*(1-2*a[x][y]*a[x][z]/(m+v))
            g2+=weight*b*b
            w+=weight*(2*b*(b/3)-(b/3)**2)
        assert d==1-k and w<=g2<=1-k*k
        assert 2*k*d+(1-k)**2==1-k*k
        p+=k*k/n**2;a3+=k/n**2;sq+=d*d/n**2
        kbad+=g2/n**2;res+=w/n**2
    assert fourth(a)==p and a3*a3<=p<=a3
    assert res<=kbad<=1-p==2*(1-a3)-sq
    return [str(x) for x in [p,a3,1-p,kbad,res]]
def scramble():
    def build(edges):
        return [[7 if i==j else (2 if tuple(sorted((i,j))) in edges else 1)
                  for j in range(4)] for i in range(4)]
    a=build({(0,1),(2,3)});b=build({(0,1),(1,2)})
    assert sorted(sum(a,[]))==sorted(sum(b,[]))
    for m in [a,b]:
        assert all(sum(row)<14 for row in m)
    assert fourth(a)!=fourth(b)
    return dict(joint_similarity=1,purities=list(map(str,[fourth(a),fourth(b)])))
def swap():
    # Positive two-state paths, unnormalised endpoints a,b and a nontrivial middle c.
    # Under F: draw i from a, then j from c. Under R: j from b, i from c.
    a=[Q(1),Q(4)];b=[Q(8),Q(3)];c=[Q(2),Q(5)]
    paths=[]
    for i,j in product(range(2),repeat=2):
        f=a[i]*c[j]/sum(a)/sum(c);r=b[j]*c[i]/sum(b)/sum(c)
        power=c[i]*b[j]/(a[i]*c[j])
        assert r/f==power*sum(a)/sum(b)
        paths.append((f,r,power))
    aff=sum(sqrt(f*r) for f,r,_ in paths)**2
    score=sum(float(f*s)*2*sqrt(u/v)/(1+float(u/v)) for f,r,u in paths for g,s,v in paths)
    assert abs(aff-score)<1e-14
    # Wrongly dropping the pair and its partition ratio changes the answer.
    bare=sum(float(f)*2*sqrt(u)/(1+float(u)) for f,r,u in paths)
    assert abs(bare-sqrt(aff))>.001
    return dict(correct=round(score,12),wrong_single=round(bare,12),true_single=round(sqrt(aff),12))
def angles():
    # The same uniform eigenvectors, one large probability and N equal tail probabilities.
    count=0;gap=[]
    for N in [2,9,100,10000,10000000]:
        for a,b in product([.67,.89,.97,.999],[.7,.91,.985,.99999]):
            def p(x):return x*x+(1-x)**2/N
            h=sqrt(a*b)+sqrt((1-a)*(1-b))
            g=acos(h)-abs(acos(p(b)**.25)-acos(p(a)**.25))
            assert g>=-1e-11
            if a==.67 and b==.985:gap.append(g)
            count+=1
    assert gap[-1]<1e-7 and min(gap)>0
    return dict(pairs=count,sharp_slack=[round(g,12) for g in gap])
def run():
    cases=[triple(m,Q(a,b)) for m in range(2,9) for b in range(2,6) for a in range(1,b)]
    bad=triple(3,Q(1,3))
    assert Q(bad[3])<Q(bad[2])
    return dict(triples=len(cases),data_leak=dict(zip(['purity','A','true_loss','leaked_upper','legal_lower'],bad)),
                wrong_lift=scramble(),paired_work=swap(),angles=angles())
if __name__=='__main__':print(json.dumps(run(),indent=2))
