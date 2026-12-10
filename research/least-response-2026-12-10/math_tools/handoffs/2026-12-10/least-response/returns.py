"""Exact coefficient checks and full-power budgets for Chat PR 1, LC1."""
from fractions import Fraction as Q
from math import comb
import sympy as s

def odd(m, delta):
    # Chebyshev T_(2m+1)(1/sqrt(delta))*sqrt(delta)
    a,b=Q(1),4/delta-3
    for _ in range(m):
        a,b=b,(4/delta-2)*b-a
    return a

def budget(m,n):
    # delta = 1/2, ||B|| <= 1/2, H = 2
    r=Q(171573,10**6)
    assert (3-r)**2 < 8 and r < 1
    def E(k): return 4*Q(1414214,10**6)*r**k/(1-r)
    assert Q(1414214,10**6)**2>2
    d=Q(1,2)
    return (d**n+2*E(m)+max(0,n-2*m-1)*E(2*m),
            n*max(d**n,d/odd(m,d)**2))

def rational_control():
    # Positive Gram, non-commuting 2x2 compressed moments.
    T=s.Matrix([[13,1,2,0,0],[1,11,1,2,0],[2,1,6,1,1],
                [0,2,1,4,1],[0,0,1,1,3]])/18
    P=s.eye(5)[:,:2]
    D=T[2:,2:]; B=T[2:,:2]
    assert all(X.is_positive_definite for X in [T,s.eye(5)-T,s.eye(3)/2-D])
    assert (T[:2,:2]*B.T*B-B.T*B*T[:2,:2])!=s.zeros(2)
    R=s.diag(1,1,1,1,0)
    S=R*T*R
    assert (T**4-S**4)[:2,:2] != s.zeros(2)
    # Compare with a basis-free pencil calculation, including dependent columns.
    Z=P.row_join(T*P); G=Z.T*Z; C=Z.T*T*Z
    assert Z.rank()==4 and S==Z*G.inv()*C*G.inv()*Z.T
    assert (P.row_join(T*P).row_join(T**2*P)).rank()==5
    for k in range(4): assert (T**k-S**k)[:2,:2]==s.zeros(2)
    def terms(op):
        pow=[s.eye(5)]
        H=[P]; W=[s.eye(2)]; U=[s.zeros(2),op[:2,:2]]
        Q0=s.eye(5)[:,2:]
        F=[Q0]; d=op[2:,2:]; b=op[2:,:2]
        for i in range(1,15):
            pow.append(pow[-1]*op)
            H.append(F[-1]*b)
            F.append(F[-1]*d)
            U.append(b.T*Q0.T*H[-1])
            W.append(pow[-1][:2,:2])
            assert W[-1]==sum((U[j]*W[i-j] for j in range(1,i+1)),s.zeros(2))
            assert pow[-1]==F[i]*Q0.T+sum(
                (H[j]*W[i-j-k]*H[k].T for j in range(i+1) for k in range(i-j+1)),s.zeros(5))
        return W,U
    A,U=terms(T); C,V=terms(S)
    for n in range(1,15):
        assert A[n]-C[n]==sum((A[i]*(U[j]-V[j])*C[n-i-j]
                              for i in range(n) for j in range(1,n-i+1)),s.zeros(2))
    # The leading missing moment is rank one. One order later it has both signs.
    assert (A[5]-C[5]).det()<0
    print('indefinite fifth moment determinant', (A[5]-C[5]).det())
    # A lone retained vacuum cannot see the high diagonal block when B=0.
    t=s.diag(1,s.Rational(1,2))
    assert (t**5-s.diag(1,0))[1,1]==s.Rational(1,32)
    # Conversely a completely uncoupled low-charge sequence may be gapless.
    for j in (2,10,100):
        x=s.Rational(j-1,j)
        assert (s.diag(1,x,0)**j)[:2,:2]==s.diag(1,x**j)
    # More accurate compressed-spectrum error cannot be used for fixed endpoints.
    p=s.Matrix([s.Rational(4,5),s.Rational(3,5)])
    T=p*p.T
    assert T*T==T and T[1,1]<s.Rational(1,2) and T[0,0]==s.Rational(16,25)

def check():
    x=s.symbols('x')
    for m in range(10):
        assert s.expand(s.chebyshevt(2*m+1,x)/x).subs(x,s.sqrt(2)) == odd(m,Q(1,2))
    for j in range(21):
        a=[comb(2*j,j)]+[2*comb(2*j,j-k) for k in range(1,j+1)]
        assert s.expand(sum(c*s.chebyshevt(k,x) for k,c in enumerate(a))-(2+2*x)**j)==0
    rational_control()
    assert Q(8,9)**7<Q(1,2)
    for L in (4,6):
        edges=3*L**3
        threshold=Q(3,2)+Q(7,edges)
        for beta,last in ((Q("2.299188"),3),(Q("2.510363"),4)):
            def old(n):return n*(n+2)/(4*beta+n+2)<=Q(3,2)+Q(1,edges)
            def new(n):
                a=n*(n+2)-threshold**2
                return a<=0 or a*a<=4*threshold**2*(1+(beta*Q(9,8))**2)
            assert old(last) and not old(last+1) and new(2) and not new(3)
    # The rational acceptance test: exp(-.289)+.000447 < .75.
    h=Q(289,1000)
    assert 1/(1+h+h*h/2+h**3/6)+Q(447,1000000)<Q(3,4)
    # Sharp weighted minimax for m=1, delta=1/2, nodes 1/2,1/8.
    t=[Q(1,2),Q(1,8)]
    l=[Q(7,3),-Q(4,3)]
    weights=[Q(7,15),Q(8,15)]
    assert sum(l)==1 and sum(x*y for x,y in zip(l,t))==1
    assert sum(weights)==1 and sum(a*a/(p*x) for a,p,x in zip(l,weights,t))==50
    assert all(x*((8*x-3)/5)**2==Q(1,50) for x in t)
    for m,n in [(3,64),(6,10**6)]:
        full,spec=budget(m,n)
        print(m,n,float(full),float(spec))
    full,spec=budget(6,10**6)
    assert full<Q('0.0049') and spec<Q('0.000447')
if __name__=="__main__":
    if not __debug__:raise RuntimeError('do not use -O')
    check()
