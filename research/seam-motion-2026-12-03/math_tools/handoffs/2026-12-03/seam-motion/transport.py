"""Exact finite path comparison and independent numerical directional checks."""
from fractions import Fraction as Q
from itertools import product
from math import prod, sqrt
import json
import numpy as np

def fixed():
    # The path law itself is rational. Reverse the non-reversible transition exactly.
    p,r,q=[[Q(i,14) for i in v] for v in ((9,4,1),(4,9,1),(1,9,4))]
    K=[[Q(i==j,4)+3*r[j]/4+(Q(0) if i==j else Q(1 if (j-i)%3==1 else -1,400)/r[i])
        for j in range(3)] for i in range(3)]
    J=[[r[j]*K[j][i]/r[i] for j in range(3)] for i in range(3)]
    assert all(min(row)>0 and sum(row)==1 for row in K+J)
    A,B=Q(9,10),Q(1,10)
    L,R,post,backward=[],[],[],[]
    for i,j in product(range(3),repeat=2):
        a,b=p[i]*K[i][j],q[j]*J[j][i]
        assert b/a==(r[i]/p[i])*(q[j]/r[j])
        d=(A*a-B*b)/(A*a+B*b)
        L.append(a);R.append(b);post.append(d)
        backward.append(q[j]*K[j][i])
    assert sum(L)==sum(R)==sum(backward)==1
    wrong=sum((A*l+B*b)*d for l,b,d in zip(L,backward,post))
    assert wrong!=A-B
    origins=[]
    for s in range(2):
        for x in range(3):
            if s==0:
                row=[(K[x][j],post[3*x+j]) for j in range(3)];w=A*p[x]
            else:
                row=[(J[x][i],post[3*i+x]) for i in range(3)];w=B*q[x]
            m=sum(t*d for t,d in row)
            origins.append((w,m,row))
    assert sum(w*m for w,m,_ in origins)==A-B
    M=sum(w*(1-m*m) for w,m,_ in origins)
    Q2=sum(w*(1-m*m)**2 for w,m,_ in origins)
    ev=sum(w*(m*m+m**4)/2 for w,m,_ in origins)
    direct=Q(0);soft=0.
    for w,m,row in origins:
        for result in product(row,repeat=4):
            a=w*prod(c for c,_ in result)
            v=[d for _,d in result]
            u=sum(v[i]*v[j] for i in range(4) for j in range(i))/6
            direct+=a*(u+prod(v))/2
            soft+=float(a)*(1-sqrt(float(1-(sum(v)/4)**2)))
    assert direct==ev==1-3*M/2+Q2/2
    assert 0<M and M*M<=Q2<=M and M**3<=4*A*B*Q2
    assert M**3/Q2>=(1-ev)**2
    overlap=sum(sqrt(float(a*b)) for a,b in zip(L,R))
    u,v,w=[np.sqrt(np.array(x,float)) for x in (p,r,q)]
    S=v[:,None]*np.array(K,float)/v[None,:]
    assert abs(u@S@w-overlap)<1.e-13
    excess=1-overlap
    D=float((u-v)@(u-v)+(v-w)@(v-w))
    tangent=w-(v@w)*v
    rhs=S@tangent
    W=float(rhs@np.linalg.pinv(np.eye(3)-S@S.T)@rhs)
    assert excess<=D/2+sqrt(excess*(2-excess)*W)+1.e-14
    one=1-2*sqrt(float(A*B))*overlap
    assert .4<=soft<=one+1.e-14
    # A hidden sign fixed for the entire protocol makes the full norm one.
    h=np.array([1.,1.])/sqrt(2)
    G=np.kron(S,np.eye(2))
    g=np.kron(rhs,h)
    assert abs(g@np.linalg.pinv(np.eye(6)-G@G.T)@g-W)<1.e-13
    assert sum(np.linalg.svd(G,compute_uv=False)>1-1.e-12)==2
    # Wrong starting law can make both certificates vanish.
    # 80% frozen plus, 20% fair block. A start forced into the fair block sees zero.
    assert Q(4,5)+Q(1,5)*Q(0)==A-B and ev>Q(2,5)
    def rnd(z):return round(float(z),11)
    return dict(paths=9,conditional_fork_tuples=len(origins)*81,wrong_reverse_label=rnd(wrong),
                exact_label='4/5',true_loss='2/5',one=rnd(one),soft=rnd(soft),V2=rnd(ev),
                sharp_two_moment=rnd(1-sqrt(float(M**3/Q2))),
                x=rnd(excess),D=rnd(D),W=rnd(W),wrong_start_loss=0,unit_singular_values=2)

def contraction():
    rng=np.random.default_rng(120392611)
    maximum=0.
    def mat(d):
        h=np.abs(rng.standard_normal(d))+.4
        return h/np.linalg.norm(h)
    for trial in range(256):
        n=2+(trial%11);size=3+(trial%6)
        g=mat(size)
        end=mat(size); H=np.linspace(g,end,n+1)
        H=H/np.linalg.norm(H,axis=1)[:,None]
        v=H[0].copy();D=np.sum(np.diff(H,axis=0)**2);W=0.
        for j in range(1,n):
            a=H[j]
            U=np.eye(size)-np.outer(a,a)
            R=U@rng.standard_normal((size,size))@U
            r=(.03+.95*rng.random())
            R*=r/np.linalg.norm(R,2)
            S=np.outer(a,a)+R
            u=U@H[j+1]
            w=S@u
            W+=w@np.linalg.solve(np.eye(size)-R@R.T,w)
            v=S.T@v
        x=1-v@H[-1]
        assert 0<=x<=2
        upper=D/2+sqrt(x*(2-x)*max(W,0))
        assert x<=upper+1.e-12
        maximum=max(maximum,x/upper)
    return dict(real_contractions=256,max_ratio=round(maximum,9))

def projections():
    rng=np.random.default_rng(4413)
    for trial in range(120):
        a=np.ones(8)/sqrt(8)
        v=rng.normal(size=8)
        P=[];w=[]
        for j in range(5):
            F=np.linalg.qr(np.column_stack((a,rng.normal(size=(8,3)))))[0]
            p=F@F.T
            P.append(p);w.append((np.eye(8)-p)@rng.normal(size=8))
        final=v.copy();c=0.
        for i,p in enumerate(P):
            q=sum(w[:i],start=np.zeros(8))
            c+=np.linalg.norm(q-p@q)**2
            final=p@final
        assert (final@sum(w))**2<=c*(v@v-final@final)+1.e-10
    return dict(ordered_projections=120)

def net():
    out=[]
    for a,c,coef,target in [('0.329','0.03158',Q(32483391617,50325000000),'0.0611654072'),
                            ('0.17','0.032217',Q(1445010413,4150000000),'0.062358129822')]:
        a,c=Q(a),Q(c)
        b=c/(1-a)
        assert coef==2-7*b/6-2*(1-a)*(1-c)
        assert Q(target)==2*c*(1-c)==2*b-7*b*b/6-coef*b
        assert (1-coef)/2>Q(target) and 2-coef-Q(7,6)>0
        out.append([str(coef),target])
    return out
if __name__=='__main__':
    print(json.dumps(dict(finite=fixed(),paths=contraction(),projections=projections(),net=net()),indent=2))
