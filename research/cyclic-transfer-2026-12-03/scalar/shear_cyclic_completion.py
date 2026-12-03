"""Sharp interval for the next moment of P^r v in the positive-contraction relaxation."""
from fractions import Fraction as Q
from pathlib import Path
import json

from .shear_cyclic_control import HERE, solve
from .shear_cyclic_extension import joint


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def psd_action(matrix, rhs):
    """Return any solution H w = b, including singular positive semidefinite H."""
    n=len(rhs)
    assert len(matrix)==n and all(len(row)==n for row in matrix)
    assert all(matrix[i][j]==matrix[j][i] for i in range(n) for j in range(i))
    h=[list(map(Q,r))+[Q(s)] for r,s in zip(matrix,rhs)]
    pivots=[]
    for k in range(n):
        assert h[k][k]>=0, "negative Schur pivot"
        if h[k][k]==0:
            assert all(h[k][j]==0 for j in range(k+1,n+1)), "PSD/range failure"
            continue
        pivots.append(k)
        h[k]=[t/h[k][k] for t in h[k]]
        for i in range(n):
            if i!=k:
                h[i]=[u-h[i][k]*v for u,v in zip(h[i],h[k])]
    z=[h[i][-1] if i in pivots else Q(0) for i in range(n)]
    assert [dot(row,z) for row in matrix]==list(rhs)
    return z


def complete(K,L,a,b,w,rho=Q(1)):
    """K=<F,F>, L=<F,PF>, a=<F,z>, b=<F,Pz>, w=||z||². Feasibility is assumed."""
    assert 0<rho<=1 and w>=0
    assert len(K)==len(L)==len(a)==len(b)
    delta=[[rho*x-y for x,y in zip(u,v)] for u,v in zip(K,L)]
    residual=[rho*x-y for x,y in zip(a,b)]
    lower_w=psd_action(L,b)
    upper_w=psd_action(delta,residual)
    low=dot(b,lower_w)
    high=rho*w-dot(residual,upper_w)
    assert 0<=low<=high<=rho*w, "incompatible bounds"
    return low,high,lower_w,upper_w


def multiply(A,B):
    return [[dot(row,column) for column in zip(*B)] for row in A]


def append(H,b,s):
    return [list(row)+[q] for row,q in zip(H,b)]+[list(b)+[s]]


def direct_reconstruction(K,L,a,b,w,end):
    # In the basis of V, PV and z, A has matrix Gram^{-1} x shifted-Gram.
    gram=append(K,a,w)
    middle=append(L,b,end)
    operator=[list(col) for col in zip(*(solve(gram,list(v)) for v in zip(*middle)))]
    assert multiply(gram,operator)==middle
    assert all(operator[i][j]==int(i==j+2) for i in range(5) for j in (0,1))
    z=[Q(0)]*4+[Q(1)]
    # At an interior value A is invertible in this fixture.
    def inverse(q):
        rows=[row[:]+[p] for row,p in zip(operator,q)]
        for j in range(len(q)):
            i=next(i for i in range(j,len(q)) if rows[i][j])
            rows[i],rows[j]=rows[j],rows[i]
            rows[j]=[v/rows[j][j] for v in rows[j]]
            for i in range(len(q)):
                if i!=j:
                    rows[i]=[v-rows[i][j]*u for v,u in zip(rows[i],rows[j])]
        return [row[-1] for row in rows]
    v=inverse(inverse(z))
    assert [dot(row,v) for row in multiply(operator,operator)]==z
    assert dot(z,[dot(r,z) for r in middle])==end


def report():
    s=json.loads((HERE/"pair.json").read_text())
    x=list(map(Q,s["nodes"]))
    g=[list(map(Q,r)) for r in s["base_gram"]]
    mass=Q(s["angular_mass"])
    angular=Q(s["angular_node"])
    def moment(i,j):
        return sum(t**i*r[j] for t,r in zip(x,g))
    def mat(i):
        c=[moment(i,k) for k in range(3)] if i else [Q(".16765"),Q(".17963"),Q(".38960")-mass]
        return [[c[0],c[1]],[c[1],c[2]]]
    def block(h):
        return [[mat(i//2+j//2+h)[i%2][j%2] for j in range(4)] for i in range(4)]
    K,L=block(0),block(1)
    a=[moment(k,j) for k in (2,3) for j in (3,4)]
    b=[moment(k,j) for k in (3,4) for j in (3,4)]
    table={}
    # Check two values of rho, including both sharp endpoints in the K,L cone.
    for name,sign in (("negative",1),("positive",-1)):
        w=moment(4,5)+sign*Q(1,10**7)
        vals=[]
        for rho in (Q(1),Q(9,10)):
            low,high,p,q=complete(K,L,a,b,w,rho)
            assert low<high
            for end in (low,high):
                M=append(L,b,end)
                H=append(K,a,w)
                psd_action(M,[Q(0)]*5)
                psd_action([[rho*t-z for t,z in zip(m,n)] for m,n in zip(H,M)],[Q(0)]*5)
            for frac in (Q(1,10**6),Q(1,2),1-Q(1,10**6)):
                direct_reconstruction(K,L,a,b,w,low+(high-low)*frac)
            if rho==1:
                v=[]
                for k in range(4):
                    G=mat(k)
                    v.extend([G[0][0],G[0][1],G[1][1]+mass*angular**k])
                v+=a+b[2:]+[w]+[mass*angular**k for k in range(4)]
                val,coef=joint(v,fit=True)
                assert val==15*w/16-high and q==coef
            vals.append({"rho":str(rho),"W5_interval":list(map(float,(low,high))),
                         "target_interval":list(map(float,(15*w/16-high,15*w/16-low))),
                         "lower_target_witness":list(map(float,q))})
        table[name]=vals
    H=[[Q(2),Q(4)],[Q(4),Q(8)]]
    a0=[Q(1),Q(2)]
    T=[[v/2 for v in row] for row in H]
    b0=[v/2 for v in a0]
    low,high,_,_=complete(H,T,a0,b0,Q(1))
    assert (low,high)==(Q(1,4),Q(3,4))
    assert complete(H,T,a0,b0,Q(1,2))[:2]==(Q(1,4),Q(1,4))
    return {"controls":table,"duplicate_word_interval":["1/4","3/4"],
            "dependent_source_interval":["1/4","1/4"],"interior_reconstructions":12}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
