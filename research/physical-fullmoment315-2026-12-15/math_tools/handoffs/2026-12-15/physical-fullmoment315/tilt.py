"""Recompute P2, P3, F1, F3 and the multilayer tests. Stdlib. No file writes."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, exp, log, prod


def key(x, y, s, t, h, Y):
    det = s*Y-t*h
    return (Y*x-t*y) % det, (s*y-h*x) % det


def verify_tiling(a, b, c, d, r):
    s, t, h, Y = a+c, r*(a-c), b-d, r*(b+d)
    def cell(p, i, j):
        return key(p*a+i, p*b+j, s, t, h, Y)
    seen = set()
    for p in range(2*r):
        for x0, x1, y0 in ((0, a, 0), (-c, 0, -h)):
            for i in range(x0, x1):
                for j in range(y0, d):
                    v = cell(p, i, j)
                    assert v not in seen
                    seen.add(v)
        for i in range(a):
            if i<a-c:
                assert cell(p, i, d) == cell(p+1, i+c, 0)
            else:
                assert cell(p, i, d) == cell(p+1, i-a, -h)
        for i in range(c):
            assert cell(p,i,0)==cell(p-1,i-c,d)
        for j in range(d):
            assert cell(p,a,j)==cell(p,-c,j-h)
        for j in range(-h,0):
            assert cell(p,0,j)==cell(p-1,-c,j+d)
    assert len(seen)==s*Y-t*h==2*r*(a*d+b*c)
    assert (s+Q(t,r))*(Y-r*h)==2*a*2*r*d
    assert (s-Q(t,r))*(Y+r*h)==2*c*2*r*b


def mm(A, B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def transpose(A):
    return list(zip(*A))


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def doubled(A):
    return [[A[a][b]*A[c][d] for b,d in product(range(len(A)),repeat=2)]
            for a,c in product(range(len(A)), repeat=2)]


def plus(A, B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]


def pwr(A, k):
    if k==1:
        return A
    if k%2==0:
        return pwr(mm(A,A),k//2)
    return mm(A,pwr(A,k-1))


def blocks(A, B, r):
    bits = list(product(range(2),repeat=4))
    M = [[sum(ax[2*i1+y1][2*i0+y0]*bx[2*j1+j0][2*z1+z0]
              for ax,bx in zip(A,B))
          for i0,z0,y0,j0 in bits] for i1,y1,z1,j1 in bits]
    R = [[0]*16 for _ in range(16)]
    S = [[0]*4 for _ in range(4)]
    for ax,bx in zip(A,B):
        R=plus(R,doubled(ax))
        for b in bx:
            S=plus(S,doubled([b[:2], b[2:]]))
    return (tr(pwr(M,2*r)),
            tr(pwr(mm(transpose(R),R),r)),tr(pwr(mm(transpose(S),S),r)))


def actual_site(seed,r):
    def T(l,r,d,u):
        i,j = l+r,d+u
        return (1+seed*(i+j)+i*j+5*seed*(i-j)**2)%7
    pair=list(product(range(2),repeat=2))
    A=[[[sum(T(l,q,y,I)*T(q,rr,i,Y) for q in (0,1)) for i,y in pair]
         for I,Y in pair] for l,rr in pair]
    B=[[[sum(T(rr,j,q,z)*T(J,l,Z,q) for q in (0,1)) for Z,z in pair]
         for J,j in pair] for l,rr in pair]
    # Direct transfer on quotient (3,1),(r,3r) via coordinate x-3y mod 8r.
    states=list(product(range(2),repeat=4))
    H=[[T(l,rr,d,u)*int(a==aa and b==bb)
        for l,u,a,b in states] for rr,aa,bb,d in states]
    def rectangle(w,t):
        words=list(product(range(2),repeat=w))
        row=[[sum(prod(T(z[i-1],z[i],D[i],U[i]) for i in range(w))
                  for z in words) for D in words] for U in words]
        return tr(pwr(row,t))
    test=blocks(A,B,r)
    independent=(tr(pwr(H,8*r)),rectangle(4,2*r),rectangle(2,4*r))
    assert independent==test, (test, independent)
    assert test[0]**2<=test[1]*test[2]


def counter():
    A=[[[1,0,0,3],[0,2,0,0],[0,0,7,0],[3,0,0,0]]]
    B=[[[7,0,0,2],[0,0,3,0],[0,3,0,0],[0,0,0,2]]]
    z,x,y=blocks(A,B,1)
    assert z*z<=x*y
    z,x,y=blocks(A,B,2)
    assert z*z>x*y
    print("abstract r=2 (Z, N_A, N_B, Z^2-N_A N_B)",z,x,y,z*z-x*y)


def spin_partial_trace():
    # Nearest-neighbour spin model with strictly positive definite bond [[5,4],[4,5]].
    pair=list(product(range(2),repeat=2))
    vec=((1,2),(2,1))
    def T(l,r,d,u):
        return sum(v[l]*v[r]*v[d]*v[u] for v in vec)
    B=[]
    for l,r in pair:
        B.append([[sum(T(r,X,h,y)*T(X,f,i,z)*T(e,A,y,g)*T(A,l,z,k)
                       for X,y,z,A in product(range(2),repeat=4))
                   for g,k,h,i in product(range(2),repeat=4)] for e,f in pair])
    R=[[0]*16 for _ in range(16)]
    W=[[0]*64 for _ in range(64)]
    for row in B:
        for entry in row:
            R=plus(R,doubled([entry[j:j+4] for j in range(0,16,4)]))
        ext=[[row[2*e+f][4*y+z] for f,z in product(range(2),range(4))]
             for e,y in product(range(2),range(4))]
        W=plus(W,doubled(ext))
    true=tr(pwr(mm(transpose(R),R),2))
    extra=tr(pwr(mm(transpose(W),W),2))
    # Compute the actual three partition functions using spins rather than four-leg tensors.
    def Z(w,n):
        bits=list(product(range(2),repeat=w))
        def weight(p,q):
            return 5 if p==q else 4
        D=[[prod(weight(x[i],x[i-1])*weight(x[i],y[i]) for i in range(w))
            for y in bits] for x in bits]
        return tr(pwr(D,n))
    assert true==Z(4,8)
    assert extra>true
    # Skew periods (5,1),(2,6), quotient length 28, shifts one and five.
    bits=list(product(range(2),repeat=5))
    H=[[(5 if x[0]==y[0] else 4)*(5 if x[0]==y[-1] else 4)
         if x[1:]==y[:-1] else 0 for y in bits] for x in bits]
    skew=tr(pwr(H,28))
    assert skew**2<=Z(4,6)*true
    print("spin (ordinary, memory, difference)",true,extra,extra-true)


def profile_support():
    total=0
    for supports in ((-3,-1),(-2,0,2),(-3,-2,0,4)):
        for base in (2,3,7):
            for u in range(-4,5):
                masses=[Q(base)**(s*u) for s in supports]
                z=sum(masses)
                first=sum(p*s for p,s in zip(masses,supports))
                second=sum(p*s*s for p,s in zip(masses,supports))
                v=second-first*first/z
                gap=sum(p*q*(s-t)**2 for p,s in zip(masses,supports)
                         for q,t in zip(masses,supports) if s<t)
                assert v==gap/z
                if len(supports)==2:
                    mirror=v/Q(base)**(sum(supports)*u)
                    assert mirror*v<=Q((supports[0]-supports[1])**4,
                                       base**((supports[1]-supports[0])*abs(u)))
                total+=1
    return total


def scale():
    cnt=0
    for s in (2,3,5,8,13,21):
        for D in range(1,30):
            q=s+Q(D,256)
            t=q-s
            S2=s*s*q*q/(q*q-t*t)
            c2=s*s/(q*q-t*t)
            x=s*q/(q*q-t*t)
            h=-s*t/(q*q-t*t)
            u=-2*x*t
            L=s+u*h/x
            assert x*L-h*u==s*s*q/(q*q-t*t)
            assert x*x-c2==h*h
            assert h/s==-t/(q*q-t*t)
            assert (L-s)==2*s*t*t/(q*q-t*t)
            assert S2==s*s+s*s*t*t/(q*q-t*t)
            for r in (1,s,ceil(s**1.5)):
                assert ((x+u/r)*(L-r*h)+(x-u/r)*(L+r*h))/2==x*L-h*u
                # Test the P3 second-order coefficient against an independent
                # direct quadratic Hessian with nonzero cross derivative.
                for xx,xy,yy in ((1,-1,2),(32,-7,3),(2,1,9)):
                    lhs=(xx*(Q(-2,r))**2+2*xy*Q(-2,r)*Q(r,s)+yy*Q(r,s)**2)/2
                    assert lhs==Q(2*xx,r*r)-Q(2*xy,s)+Q(yy*r*r,2*s*s)
                    cnt+=1
    return cnt


def moments():
    tested=0
    for Q0 in (2,5,10,50,100,1000):
        for t in (110,180,500):
            for u in (1,3,9):
                for v in (1,5,8):
                    def marked(b):
                        return sum((min(k%Q0,(-k)%Q0)**2)*exp(k/40+b/(1+j)-.5*(1+j%3)*b*b/t)
                            for j,k in enumerate((3,7,49,50,213)))
                    assert (log(marked(0)) <=
                            (v*log(marked(-u))+u*log(marked(v)))/(u+v)+1.5*u*v/t+1e-10)
                    tested+=1
    return tested


def profile():
    tested=0
    for m,u,v,p in product((3,7,12),range(-5,2),range(-4,5),(Q(1,4),Q(1,2),Q(3,4))):
        alpha=Q(1,m)
        ell=-Q(2+u*u,m)
        var=Q(abs(v),m*m)
        s=p*(1-p)
        a,b,c=s*ell*ell+p*var,s*ell*alpha,s*alpha*alpha
        kappa=Q(1,4*m*m)
        assert a*c>(b+kappa)**2
        for w in (Q(1,7),Q(2,5),Q(3,8),Q(4,5)):
            x,y=Q(1+u,5),Q(2-v,3)
            offsets=[(w,x,y),(1-w,-w*x/(1-w),-w*y/(1-w))]
            assert sum(l*i for l,i,j in offsets)==sum(l*j for l,i,j in offsets)==0
            lhs=sum(l*(a*i*i+2*b*i*j+c*j*j)/2 for l,i,j in offsets)
            assert lhs>=-kappa*sum(l*i*j for l,i,j in offsets)
            tested+=1
    return tested


def weights():
    tested=0
    for d in range(1,10):
        for trial in range(1,12):
            x=[-((j*trial+trial)%11)/12 for j in range(d)]
            def probs(b):
                z=[exp(b*(v-max(x))) for v in x]
                return [v/sum(z) for v in z]
            p,q=probs(1),probs(3)
            J=[[(a+b+trial)%7 for a in range(d)] for b in range(d)]
            def W(ps):
                r=sum(ps[i]*J[i][i] for i in range(d))
                out=0
                for i,j in product(range(d),repeat=2):
                    w=ps[i] if ps[i]==ps[j] else (ps[i]-ps[j])/(log(ps[i])-log(ps[j]))
                    out+=w*(J[i][j]-(r if i==j else 0))**2
                return out
            assert W(q)<=d*W(p)+1e-11
            tested+=1
    return tested


if __name__=='__main__':
    many=0
    for a,b in product(range(2,7),repeat=2):
        for c,d,r in product(range(1,a),range(1,b),range(1,7)):
            verify_tiling(a,b,c,d,r)
            many+=1
    for seed,r in product(range(1,6),range(1,5)):
        actual_site(seed,r)
    print("tilings, direct homogeneous site networks", many,20)
    counter()
    spin_partial_trace()
    print("G1 finite support identities",profile_support())
    print("P3 quadratic forms, P2 finite tests, F1/F3 forms, P8 weights",
          scale(), moments(), profile(), weights())
