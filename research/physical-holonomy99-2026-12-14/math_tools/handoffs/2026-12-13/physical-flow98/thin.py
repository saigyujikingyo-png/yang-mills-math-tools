"""Finite checks for BRIDGE, TRACE and BANK. No numerical packages."""
from collections import defaultdict
from fractions import Fraction as Q
import itertools
import math


def matmul(X,Y):
    cols = list(zip(*Y))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in X]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def power(A,k):
    B = eye(len(A))
    for _ in range(k):
        B = matmul(B,A)
    return B


def inv_matrix(A):
    n = len(A)
    B = [list(map(Q,row+v)) for row,v in zip(A,eye(n))]
    for i in range(n):
        den = B[i][i]
        assert den > 0
        B[i] = [x/den for x in B[i]]
        for j in range(n):
            if i != j:
                B[j] = [v-B[j][i]*u for u,v in zip(B[i],B[j])]
    return [row[n:] for row in B]


def residual_check(T):
    """Select columns by prefix scores on one genuine finite Q8 transfer."""
    n = len(T)
    assert n == 8
    e = list(range(n))
    A = power(T,3)
    C = [[Q(x) for x in row] for row in A]
    I = []
    num = 0
    hist = []
    while tr(C)>0:
        C2 = matmul(C,C)
        if I:
            R = [[A[j][i] for i in I] for j in e]
            RS = [list(r) for r in zip(*R)]
            H = inv_matrix([[A[j][i] for i in I] for j in I])
            RHR = matmul(matmul(R,H),RS)
            assert all(C[i][j] == A[i][j]-RHR[i][j] for i in e for j in e)
        def ratio(ids):
            nonlocal num
            den = sum(C[i][i] for i in ids)
            x = sum(C2[i][i] for i in ids)
            # Reconstruct the prefix trace only from A and the selected columns.
            if I:
                PR = [[int(i in ids)*v for v in row] for i,row in enumerate(R)]
                rpr = matmul(RS,PR)
                x0 = sum(sum(t*t for t in A[i]) for i in ids)
                x0 -= 2*tr(matmul(H,matmul(RS,matmul(A,PR))))
                x0 += tr(matmul(matmul(H,matmul(RS,R)),matmul(H,rpr)))
                d0 = sum(A[i][i] for i in ids)-tr(matmul(H,rpr))
                assert (x,den) == (x0,d0)
                num += 1
            return x/den if den else Q(-1)
        ids = e[:]
        r0 = ratio(ids)
        while len(ids)>1:
            m = len(ids)//2
            ids = max((ids[:m],ids[m:]),key=ratio)
        j = ids[0]
        assert ratio(ids)>=r0 and C[j][j]>0
        I.append(j)
        hist.append(round(float(tr(C2))/float(tr(matmul(A,A))),11))
        C = [[C[r][l]-C[r][j]*C[j][l]/C[j][j] for l in e] for r in e]
        assert all(C[i][i]>=0 for i in e)
    assert all(x==0 for row in C for x in row)
    H = inv_matrix([[A[j][i] for i in I] for j in I])
    G = matmul(A,A)
    small = matmul(H,[[G[j][i] for i in I] for j in I])
    assert tr(power(small,3)) == tr(power(T,9))
    return {"pivots":I,"prefix_identities":num,"HS2_fraction":hist,
            "trace_9":str(tr(power(T,9)))}


def tables_check(group,prod,face):
    """Shared-position moments using two copies per link."""
    f = {(x,y):face(prod(x,2,y,3))*face(prod(3,x,4)) for x in group for y in group}
    Z = Q(sum(f.values()),64)
    F2 = Q(0)
    for w in itertools.product(group,repeat=4):
        terms = [f[x,y] for x in w[:2] for y in w[2:]]
        F2 += Q(sum(terms),4*Z)**2
        for z in terms:
            jac = Q(4*z,sum(terms))
            assert Q(z,jac)==Q(sum(terms),4)
    overlap = Q(1)
    for j in range(2):
        overlap += sum(Q(sum(v for a,v in f.items() if a[j] == x),8*Z)**2 for x in group)/8
    overlap += sum(Q(x,Z)**2 for x in f.values())/64
    assert F2/4096 == overlap/4
    return {"arrays":4096,"jacobians":4*4096,"exact_second_moment":str(F2/4096)}


def candidate_check(T):
    """Two 3-step arcs on an exact Q8 ring. The finite model uses counting measure."""
    n = len(T)
    row = sum(T[0])
    assert all(sum(r)==row for r in T)
    A = power(T,3)
    S = tr(A)
    Z = tr(power(T,6))
    K = Q(S,row**3)
    assert Q(S*S,Z)>=K>=1
    nu = [Q(A[i][i],S) for i in range(n)]
    assert sum(nu)==1
    density = [[Q(A[i][j]*A[j][i],Z*nu[i]*nu[j]) for j in range(n)] for i in range(n)]
    assert max(max(row0) for row0 in density)<=K**2
    moment = [Q(0),Q(0)]
    for i,j,k,l in itertools.product(range(n),repeat=4):
        p = nu[i]*nu[j]*nu[k]*nu[l]
        score = (density[i][k]+density[i][l]+density[j][k]+density[j][l])/4
        moment[0] += p*score
        moment[1] += p*score*score
    m1 = sum(nu[i]*sum(nu[j]*density[i][j] for j in range(n))**2 for i in range(n))
    m2 = sum(nu[i]*nu[j]*density[i][j]**2 for i in range(n) for j in range(n))
    assert moment[0]==1 and moment[1]==(1+2*m1+m2)/4
    assert moment[1]-1 <= (1+K/2)**2-1
    # Here the exact closed kernel and exact proposal have prefactor one.
    assert moment[1] <= (1+(K-1)/2)**2
    # Full first-layer tables enumerating all Q8 values at each link.
    lists = ((0,1,6),(0,1,2),(0,4,7),(4,4,2))
    def full(x,y,z,u,v):
        out = []
        for (a,b),c in zip(((x,y),(y,x),(z,u),(v,z)),lists):
            out.append([Q(A[a][i]*A[i][b],3*nu[i]) for i in c])
        weight = math.prod(sum(x) for x in out) * A[u][v]
        # Instead of factoring the 4 arms, enumerate all M^4 positions.
        brute = sum(math.prod(row[j] for row,j in zip(out,sel))
                    for sel in itertools.product(range(3),repeat=4))*A[u][v]
        assert weight==brute
        return weight
    a,b = full(0,1,2,3,4), full(2,1,0,3,4)
    assert a!=b and a*min(1,b/a)==b*min(1,a/b)
    z = 2*math.sqrt(float(a*b))/float(a+b)
    return {"candidate_arrays":n**4,"K_3":str(K),"second_moment":str(moment[1]),
            "joint_positions_per_layout":3**4,"exchange_ratio":str(b/a),
            "exchange_score":round(z,11)}


def verify_thin(group,prod,inv,face):
    T = [[sum(face(prod(g,y,inv(g),inv(x))) for g in group) for y in group] for x in group]
    assert T == [list(col) for col in zip(*T)]
    return {"Q8_cyclic_transfer":candidate_check(T),"Q8_Schur":residual_check(T),
            "Q8_Haar_tables":tables_check(group,prod,face)}
