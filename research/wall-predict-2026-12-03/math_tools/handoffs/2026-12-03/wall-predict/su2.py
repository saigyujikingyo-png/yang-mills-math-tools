"""Direct SU(2) one-bond and two-bond signed checks. Not a lattice ensemble."""
from itertools import product
from math import exp, log, sqrt, sin, cos, pi, tanh
from random import Random
import json


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def star(x):
    return (x[0],-x[1],-x[2],-x[3])


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def length(x):
    return sqrt(dot(x,x))


def unit(g):
    vals=[g.gauss(0,1) for _ in range(4)]
    n=length(vals)
    return tuple(v/n for v in vals)


def test():
    rng=Random(781712)
    basis=tuple(tuple(int(j==k) for k in range(4)) for j in range(4))
    def site():
        return tuple(unit(rng) for _ in range(6))
    def change(x):
        h=unit(rng)
        return tuple(mul(h,v) for v in x)
    def vector(x,y,v):
        return tuple(map(sum,zip(*(mul(mul(a,c),star(b)) for a,b,c in zip(x,y,v)))))
    maxerr=[0.]*5
    def note(i,e):
        maxerr[i]=max(maxerr[i],abs(e))
        assert abs(e)<2e-11,(i,e)
    def kernel(x,y,v,beta):
        h=vector(x,y,v)
        by_basis=[sum(dot(a,mul(mul(g,b),star(c))) for a,b,c in zip(x,y,v)) for g in basis]
        note(0,max(abs(a-b) for a,b in zip(h,by_basis)))
        n=length(h)
        note(1,n-length(vector(change(x),change(y),v)))
        z=beta*n
        t=s=1.
        dz=0.
        for m in range(1,81):
            t *= (z*z/4)/(m*(m+1))
            s += t
            dz += 2*m*t
        # Independent Haar radial integration of exp(z t) and the electric cost.
        nodes=[(pi*j/97) for j in range(1,97)]
        weights=[2*sin(t)**2*exp(z*cos(t))/97 for t in nodes]
        note(2,sum(weights)/s-1)
        cost=6-dz/(beta*s)
        note(3,cost-sum(w*(6-n*cos(t)) for w,t in zip(weights,nodes))/sum(weights))
        return s*exp(-6*beta),cost
    counts=[0,0,0]
    examples=[]
    singles=0
    for beta in (0.3,2.299188,2.510363,6.):
        for trial in range(12):
            X,Y,U,V=site(),site(),site(),site()
            e,h=unit(rng),unit(rng)
            def rot(b):
                return mul(mul(e,b),star(h))
            A,B,C,D=X[0],Y[0],U[0],V[0]
            val=lambda x,y: exp(beta*(dot(x,rot(y))-1))
            j=log((val(A,C)*val(B,D))/(val(A,D)*val(B,C)))/2
            j2=beta*dot(tuple(a-b for a,b in zip(A,B)),rot(tuple(a-b for a,b in zip(C,D))))/2
            note(4,j-j2)
            singles+=1
            mids=[site() for _ in range(4)]
            wall1,wall2=site(),site()
            K=[[kernel(x,y,wall1,beta) for y in mids] for x in (X,Y)]
            L=[[kernel(x,y,wall2,beta) for y in (U,V)] for x in mids]
            d0=6-length(vector(X,Y,(basis[0],)*6))
            for a in range(4):
                for b in range(a+1,4):
                    t=log(K[0][a][0]*K[1][b][0]/(K[1][a][0]*K[0][b][0]))/2
                    u,v=(a,b) if t>=0 else (b,a)
                    assert abs(t)<=2*beta*d0+beta*(K[0][u][1]+K[1][v][1])/2+1e-10
                    counts[0]+=1
            # Positive collocation weights stand for the central one-slice factors.
            w=(.1,.2,.3,.4)
            H=[[sum(w[l]*K[i][l][0]*L[l][j][0] for l in range(4)) for j in range(2)] for i in range(2)]
            A,B=H[0][0]*H[1][1],H[0][1]*H[1][0]
            s,r,total=0.,0.,0.
            for a,b in product(range(4),repeat=2):
                u,v=K[0][a][0]*K[1][b][0],K[0][b][0]*K[1][a][0]
                p,q=L[a][0][0]*L[b][1][0],L[b][0][0]*L[a][1][0]
                mass=w[a]*w[b]*(u+v)*(p+q)/2
                signed=(u-v)*(p-q)/((u+v)*(p+q))
                s+=mass*signed
                r+=mass*abs(signed)
                total+=mass
            assert abs(total/(A+B)-1)<1e-12 and abs(s/total-(A-B)/(A+B))<1e-12
            counts[1]+=int(s<0)
            counts[2]+=int(r>abs(s)+1e-9*total)
            if beta==2.299188 and s<0 and r>abs(s)+.01*total and not examples:
                examples.append(dict(beta=beta,trial=trial,signed=s/total,
                                     unsigned=r/total,quarter=tanh(log(A/B)/4)))
    assert examples and all(counts)
    return dict(checks=["basis","gauge","Haar","cost","single J"],max_errors=maxerr,
                single_columns=singles,preferred_cost_tests=counts[0],two_bond=48,
                negative=counts[1],strict_loss_from_absolute=counts[2],example=examples[0])


if __name__=="__main__":
    print(json.dumps(test(),indent=2))
