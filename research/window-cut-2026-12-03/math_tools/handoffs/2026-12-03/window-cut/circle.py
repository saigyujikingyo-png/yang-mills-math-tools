"""Finite transfer control. Genuine complementary weight on each moving cut."""
from fractions import Fraction as Q
from itertools import product
import json
from rational import tr,sc,add,mul,psd,require,project
from window import rows,gram,diag,factor


def outer(a,b):
    return [[x*y for y in b] for x in a]


def run(T,N,l,r):
    m=2*l+r
    assert N-2*m>=2 and all(i>0 for row in T for i in row)
    M=[[[1,0],[0,1]]]
    for _ in range(2*N):
        M.append(mul(M[-1],T))
    y=N//2-1
    source=mul(mul(M[y],[[1,0],[0,-1]]),M[N-y])
    Z=M[2*N][0][0]+M[2*N][1][1]
    f=[]
    H=[]
    g=[[[1,2],[-1,1]],[[3,-2],[2,-1]]]
    Qj=[]
    Rj=[]
    wrong=[]
    for j in range(m+1):
        A=M[N+2*j]
        B=M[N-2*j]
        t=mul(mul(M[j],source),M[j])
        u=[mul(mul(M[j],[[M[N][i][h]*b[i][h] for h in range(2)] for i in range(2)]),M[j]) for b in g]
        f.append([[Q(t[i][h],A[i][h]) for h in range(2)] for i in range(2)])
        pairs=list(product(range(2),repeat=2))
        assert sum(A[i][h]*B[h][i] for i,h in pairs)==Z
        def cross(C,D):
            return sum(Q(C[i][h]*D[i][h]*B[h][i],A[i][h]*Z) for i,h in pairs)
        H.append(cross(t,t))
        Qj.append([[cross(a,b) for b in u] for a in u])
        Rj.append([cross(a,t) for a in u])
        wrong.append(Q(sum(t[i][h]**2 for i,h in pairs),sum(A[i][h]**2 for i,h in pairs)))
    d=[a-b for a,b in zip(H,H[1:])]
    assert min(d)>0 and H[0]==wrong[0] and H[-1]!=wrong[-1]
    w=rows(m,l,r)
    D=gram(d,w)
    # Read each unequal-arm conditional cross at the minimum of independently drawn endpoints.
    for i,h in product(range(2),repeat=2):
        J1=range(r+i*l+1,r+(i+1)*l+1)
        J2=range(r+h*l+1,r+(h+1)*l+1)
        assert D[i][h]==sum(H[0]-H[min(j,k)] for j in J1 for k in J2)/(l*l)
    # Given the original pair of walls, remove the open complementary path.
    # The path runs from N to 0. Average over only its interior.
    first=[[[Q(0),Q(0)] for _ in range(2)] for _ in range(2)]
    G=diag(Q(0),Q(0))
    J=diag(Q(0),Q(0))
    # Use unnormalized inner integer weights before summation.
    for a,b in product(range(2),repeat=2):
        avg=0
        z0=f[0][b][a]
        base=M[N][b][a]
        for inner in product(range(2),repeat=N-1):
            x=(a,)+inner+(b,)
            mass=1
            for i in range(N):
                mass*=T[x[i]][x[i+1]]
            avg+=mass
            ends=[f[j][x[-j-1]][x[j]] for j in range(r+1,m+1)]
            z=[z0-sum(ends[i*l:(i+1)*l])/l for i in range(2)]
            u=[h[b][a] for h in g]
            for i in range(2):
                first[a][b][i]+=mass*z[i]
                for h in range(2):
                    G[i][h]+=base*mass*z[i]*z[h]
                    J[i][h]+=base*mass*u[i]*z[h]
        assert avg==M[N][a][b]
    G=sc(Q(1,Z),G)
    J=sc(Q(1,Z),J)
    assert G==D
    V=diag(Q(0),Q(0))
    for a,b in product(range(2),repeat=2):
        V=add(V,sc(Q(1,Z),outer(first[a][b],first[a][b])))
    B=add(D,V,-1)
    assert psd(B)
    for i,h in product(range(2),repeat=2):
        assert J[h][i]==Rj[0][h]-sum(Rj[j][h] for j in range(r+i*l+1,r+(i+1)*l+1))/l
    C0=add(Qj[0],Qj[-1],-1)
    require(D,project(C0,J))
    # T[0,0]T[1,1]/T[0,1]^2 <= x^2.
    x=next(Q(i,10) for i in range(10,201) if Q(i,10)**2*T[0][1]**2>=T[0][0]*T[1][1])
    Ti=[sum(d[pos+1:pos+l]) for pos in (r,r+l)]
    cap=sc(factor(x,1)/l**2,diag(*Ti))
    require(cap,B)
    return dict(N=N,l=l,pairs=2**(N+1),ratio_floor_e9=(10**9*B[0][0]/D[0][0])//1,
                endpoint_norm=H[-1],wrong_norm=wrong[-1],x=x)


if __name__=='__main__':
    # Deterministic printed ratios as exact floors.
    cases=[run([[3,1],[1,2]],10,2,0),run([[7,5],[5,6]],12,2,1),
           run([[4,3],[3,5]],14,3,0)]
    print(json.dumps(cases,sort_keys=True,default=str,indent=2))
