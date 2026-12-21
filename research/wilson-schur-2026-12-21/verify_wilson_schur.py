"""WS434--451 arithmetic and algebra checks, Python 3.10+ standard library.
The 1D checks are exact comparisons of identities on weighted chains. They
are not a replacement for the Wilson law or a test of its infrared spectrum.
"""
from fractions import Fraction as Q
from collections import defaultdict


def verify_polynomial():
    # A chain, optionally closed with a winding edge. Lifted displacements
    # differ from differences of indices for this edge. Test both cases.
    def add(x,y,c=1):
        return [u+c*v for u,v in zip(x,y)]
    def dot(x,y):
        return sum(u*v for u,v in zip(x,y))
    def K(x):
        return [w[i]*(x[i]-x[(i+1)%N])+w[i-1]*(x[i]-x[i-1]) for i in range(N)]
    def B(x):
        return add(x,K(x),-Q(1,12))
    def mult(Z):
        out=defaultdict(Q)
        for (j,r),x in Z.items():
            out[j,r] += (1-(w[j]+w[j-1])/12)*x
            out[(j-1)%N,r-1] += w[j-1]*x/12
            out[(j+1)%N,r+1] += w[j]*x/12
        return out
    count=0
    for w in [[Q(1)]*5, [Q(1),Q(2),Q(1,3),Q(1,4),Q(1,2)],
              [Q(1),Q(2),Q(1,3),Q(1,4),Q(0)]]:
        N=len(w)
        kappa=sum(w)
        d=add(w[-1:]+w[:-1],w,-1)
        ideal=Q(N*N)/sum(1/q for q in w) if min(w)>0 else Q(0)
        v=[Q(0)]
        for i in range(N-1):
            v.append(v[-1]+1-ideal/(N*w[i]))
        assert K(v)==d
        assert kappa-dot(d,v)==ideal
        assert sum(w[i]*(1-v[(i+1)%N]+v[i])**2 for i in range(N))==ideal
        Z0={(i,0):Q(1) for i in range(N)}
        Z1=mult(Z0)
        a0,a1=v,B(v)
        z=[Q(0)]*N
        last=kappa
        for n in range(1,41):
            # Left hand side of (446) via convolution. The right hand
            # side uses v solving Kv=d and b_n(K) via another recurrence.
            lhs=Q(6,n*n)*sum(r*r*coef for (j,r),coef in Z1.items())
            rhs=ideal+Q(12,n*n)*dot(v,add(v,a1,-1))
            assert lhs==rhs and ideal<=lhs<=kappa
            if min(w)==max(w):
                assert lhs==kappa
            # Krylov polynomial from (441)
            z=add(z,add(d,K(z),-1),Q(1,24))
            cost=kappa-2*dot(z,d)+dot(z,K(z))
            assert ideal<=cost<=last
            last=cost
            a0,a1=a1,add([-u for u in a0],B(a1),2)
            out=mult(Z1)
            Z0,Z1=Z1,{k:2*out.get(k,Q(0))-Z0.get(k,Q(0)) for k in set(out)|set(Z0)}
            count+=1
    print("WS441,446: exact polynomial and inverse-response checks",count)


def verify_pairflow():
    # Weighted 7-cycle with winding 7, with nonconstant conductance. The divergence
    # free projection equals a constant flux divided by conductance.
    w=list(map(Q,[1,1,2,3,1,2,4]))
    flux=Q(len(w))/sum(1/t for t in w)
    v=[flux/t for t in w]
    assert sum(v)==len(w)
    assert all(w[i]*v[i]==w[i-1]*v[i-1] for i in range(len(w)))
    assert sum(t*u*u for t,u in zip(w,v))==flux*len(w)
    assert [2*1+4*Q(1,4),12*Q(1,4)]==[3,3]
    print("P4-P6: cycle projection and midpoint degrees verified")



def verify_band():
    from math import sqrt
    from random import Random
    rng=Random(433014)
    one=(1.,0.,0.,0.)
    zero=(0.,0.,0.,0.)
    def add(*xs):
        return tuple(map(sum,zip(*xs)))
    def scale(t,x):
        return tuple(t*y for y in x)
    def sub(x,y):
        return add(x,scale(-1,y))
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def mul(x,y):
        a,b,c,d=x
        e,f,g,h=y
        return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
                a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f)
    def prod(*xs):
        z=one
        for x in xs:
            z=mul(z,x)
        return z
    def bar(x):
        return (x[0],-x[1],-x[2],-x[3])
    def im(x):
        return (0.,*x[1:])
    def pure():
        return tuple([0.]+[rng.uniform(-1,1) for _ in range(3)])
    def unit():
        x=tuple(rng.gauss(0,1) for _ in range(4))
        return scale(dot(x,x)**(-.5),x)
    def cross(x,y):
        return (0.,x[2]*y[3]-x[3]*y[2],x[3]*y[1]-x[1]*y[3],x[1]*y[2]-x[2]*y[1])
    def L(U,a,b):
        return sub(mul(a,U),mul(U,b))
    def formula9(U,V,u,v):
        P=mul(V,bar(U))
        W=mul(sub(v,u),bar(U))
        F,w=im(P),im(W)
        return add(scale(P[0]-1,w),scale(-W[0],F),cross(F,w))
    errors={}
    def test(k,l,r):
        err=max(map(abs,sub(l,r))) if isinstance(l,tuple) else abs(l-r)
        errors[k]=max(errors.get(k,0.),err)
        assert err<3e-12,(k,l,r,err)
    for _ in range(160):
        # Four arbitrary noncommuting outer and inner spatial edges, plus time legs.
        legs=[unit() for j in range(4)]
        U=[unit() for j in range(4)]
        Q=[unit() for j in range(4)]
        V=[prod(legs[i],Q[i],bar(legs[(i+1)%4])) for i in range(4)]
        R=one
        for i,(x,y) in enumerate(zip(U,V)):
            prefix=prod(*U[:i])
            P=mul(y,bar(x))
            R=prod(R,prefix,P,bar(prefix))
            test("B1",P,prod(legs[i],Q[i],bar(legs[(i+1)%4]),bar(x)))
            u=mul(pure(),x)
            v=mul(pure(),y)
            a,b=pure(),pure()
            lu,lv=L(x,a,b),L(y,a,b)
            # Negative second derivative in both time legs along a,b.
            K=(dot(a,a)+dot(b,b))*dot(x,y)+2*dot(x,prod(a,y,b))
            test("B2",K,dot(lu,lv))
            Gp=dot(x,L(v,a,b))
            Gm=dot(u,lv)
            test("B2",Gp,-dot(lu,v))
            test("B7",Gp-Gm,dot(sub(lv,lu),sub(v,u))-dot(lv,v)-dot(lu,u))
            test("B7",Gp+Gm,dot(add(v,u),sub(lv,lu))-dot(lv,v)+dot(lu,u))
            rhs=add(mul(sub(P,one),sub(a,prod(x,b,bar(x)))),scale(2,cross(a,im(P))))
            test("B8",mul(sub(lv,lu),bar(x)),rhs)
            f=formula9(x,y,u,v)
            g=formula9(bar(x),bar(y),bar(u),bar(v))
            test("B9",dot(sub(lv,lu),sub(v,u)),dot(f,a)+dot(g,b))
            test("B9",g,scale(-1,im(mul(bar(sub(y,x)),sub(v,u)))))
        test("B10",R,prod(legs[0],*Q,bar(legs[0]),bar(prod(*U))))
        # Time stationarity on a homogeneous ring: outer links 1, inner links V.
        # Pure gauge variations solve the temporal Jacobi equation exactly.
        n=5
        V=unit()
        outer=[pure() for j in range(n)]
        inner=[pure() for j in range(n)]
        A=list(map(sub,outer,inner))
        Z=[pure() for j in range(n)]
        def deriv(X,b):
            return [L(X,b[i],b[(i+1)%n]) for i in range(n)]
        def pair(a,b):
            return sum(map(dot,a,b))
        u,v=deriv(one,outer),deriv(V,inner)
        au,av=deriv(one,A),deriv(V,A)
        zu,zv=deriv(one,Z),deriv(V,Z)
        test("B2",pair(au,zv),pair(av,zu))
        test("B2",pair(au,zv),pair(zv,u)-pair(zu,v))
        raw=pair(v,u)-pair(au,v)+2*pair(zu,v)+pair(zu,zv)
        du,dv=[sub(z,scale(.5,a)) for z,a in zip(zu,au)],[sub(z,scale(.5,a)) for z,a in zip(zv,av)]
        test("B3/B4",raw,pair(v,u)+pair(au,av)/4+pair(du,v)+pair(dv,u)+pair(du,dv))
        # Polynomial filter and the perfect square in B14.
        t=rng.uniform(0.,12.)
        n=rng.randrange(1,64)
        def pn(n):
            return sum((1-t/12)**j for j in range(n))/12
        test("B5",2*pn(n)-t*pn(n)**2,pn(2*n))
        c=2/sqrt(3)
        test("B14",(c*c-1)*t*t+(4*c-t)*(12*c-t),(c*t-8)**2)
    print("Band: 640 oriented electric faces, 160 cubes, 160 temporal Jacobi tests; max errors",errors)
    return max(errors.values())



def verify_flux():
    import math
    from itertools import product,combinations
    from random import Random
    rng=Random(433)
    N=9
    L=(N,N,4,4)
    theta=2*math.pi/N**2
    gap=2-math.sqrt(2)-6*math.sin(theta)
    assert gap>0
    X=list(product(*(range(n) for n in L)))
    E=[(x,i) for x in X for i in range(4)]
    def step(x,i):
        return x[:i]+((x[i]+1)%L[i],)+x[i+1:]
    def mul(x,y):
        a,b,c,d=x
        e,f,g,h=y
        return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
                a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f)
    def bar(x):
        return (x[0],-x[1],-x[2],-x[3])
    def rot(a):
        return (math.cos(a),math.sin(a),0.,0.)
    def add(*xs):
        return tuple(map(sum,zip(*xs)))
    def scale(s,x):
        return tuple(s*t for t in x)
    def sq(x):
        return sum(t*t for t in x)
    def jets(a,b):
        x,dx,ddx=a
        y,dy,ddy=b
        return (mul(x,y),add(mul(dx,y),mul(x,dy)),
                add(mul(ddx,y),scale(2,mul(dx,dy)),mul(x,ddy)))
    def jetprod(seq):
        z=(one,zero,zero)
        for t in seq:
            z=jets(z,t)
        return z
    def inv(j):
        return tuple(map(bar,j))
    one=(1.,0.,0.,0.)
    zero=(0.,0.,0.,0.)
    n=(0.,1.,0.,0.)
    U={(x,i):rot((math.pi/(2*N*N)-N*theta*x[1]*(x[0]==N-1),
                    theta*x[0],math.pi/8,0.)[i]) for x,i in E}
    def calc(h,check=False):
        j={e:(U[e],mul(h[e],U[e]),scale(-sq(h[e]),U[e])) for e in E}
        d=[]
        dd=[]
        err=0
        for x in X:
            for i,k in combinations(range(4),2):
                p,dp,ddp=jetprod([j[x,i],j[step(x,i),k],inv(j[step(x,k),i]),inv(j[x,k])])
                if check:
                    ref=rot(theta) if (i,k)==(0,1) else one
                    err=max(err,max(abs(a-b) for a,b in zip(p,ref)))
                d.append(dp[0])
                dd.append(ddp[0])
        if check:
            looppairing=0.
            for x in X:
                if x[0]:
                    continue
                w=jetprod(j[(k,)+x[1:],0] for k in range(N))
                wn,dwn,_=jetprod([w]*N)
                err=max(err,max(abs(a-b) for a,b in zip(wn,n)))
                looppairing-=dwn[0]/N
            err=max(err,abs(looppairing-math.fsum(h[x,0][1] for x in X)))
        return math.fsum(d),math.fsum(dd),err
    def rand():
        return rng.uniform(-1,1)
    h={e:(0.,rand(),rand(),rand()) for e in E}
    d,_,err=calc(h,True)
    assert abs(d)<1e-10 and err<1e-10
    q={e:(0.,0.,rand(),rand()) if e[1]!=2 else zero for e in E}
    g={x:(0.,rand(),rand(),rand()) for x in X}
    q2={(x,i):add(q[x,i],g[x],scale(-1,mul(mul(U[x,i],g[step(x,i)]),bar(U[x,i])))) for x,i in E}
    dq,H,_=calc(q)
    dg,Hg,_=calc(q2)
    assert abs(dq)+abs(dg)<1e-10
    assert H<=-gap*sum(map(sq,q.values()))
    assert abs(H-Hg)<1e-8
    Y={(x,i):n if i==0 else zero for x,i in E}
    assert abs(calc(Y)[1])<1e-10
    z={x:rand() for x in X}
    Z={(x,i):scale(z[x],Y[x,i]) for x,i in E}
    Hz=calc(Z)[1]
    costs=[]
    pairs=[]
    for x in X:
        for i in range(1,4):
            w=math.cos(theta) if i==1 else 1.
            a=z[step(x,i)]-z[x]
            costs.append(w*a*a)
            pairs.append(w*(a+(i==3))**2)
    assert abs(math.fsum(costs)+Hz)<1e-8
    assert abs((math.fsum(pairs)+Hz)/len(X)-1)<1e-12
    print("F1-F5: grid",L,"plaquettes",6*len(X),"gap coefficient",gap,
          "Wilson/gradient error",err,"gauge error",abs(H-Hg),
          "flux cost after linear cancellation",(math.fsum(pairs)+Hz)/len(X))



from fractions import Fraction as Fr
from math import asinh, fsum, sinh


def toron_solve(m, q, exact=True):
    """Dirichlet tridiagonal solve in slots 1,...,3m-1, including padding."""
    num = Fr if exact else float
    n = 3*m
    diag = 2 + num(1)/(m*m)
    piv = [num(0)] + [diag]*(n-1)
    rhs = [num(0) for _ in range(n+1)]
    rhs[q] = num(1)/q
    for j in range(2, n):
        piv[j] -= num(1)/piv[j-1]
        rhs[j] += rhs[j-1]/piv[j-1]
    for j in range(n-1, 0, -1):
        rhs[j] = (rhs[j]+rhs[j+1])/piv[j]
    return rhs


def toron_exact(m, q):
    n = 3*m
    c = toron_solve(m, q)
    ell = [max(Fr(0), Fr(q-j, q)) for j in range(n+1)]
    ell[0] = Fr(0)  # Dirichlet interior vector, not the boundary velocity
    def diff(x, j):
        return 2*x[j]-x[j-1]-x[j+1]
    def green(j, k):
        return min(j, k)-Fr(j*k, n)
    for j in range(1, n):
        assert diff(ell, j) == (j == 1)-Fr(j == q, q)
        assert diff(c, j)+c[j]/(m*m) == Fr(j == q, q)
    for k in (q, m, 2*m):
        g = [green(j, k) for j in range(n+1)]
        assert all(diff(g, j) == (j == k) for j in range(1, n))
    assert green(m, m) == green(2*m, 2*m) == Fr(2*m, 3)
    assert green(m, 2*m) == Fr(m, 3)
    u, v = c[m], c[2*m]
    for x, y in [(1, 0), (0, 1), (-17, 31)]:
        z = [Fr(0)]*(n+1)
        for j in range(m+1):
            z[j] = Fr(j*x, m)
            z[m+j] = Fr((m-j)*x+j*y, m)
            z[2*m+j] = Fr((m-j)*y, m)
        assert z[q]/q == Fr(x, m)
        proj = z[q]/q - sum(c[j]*z[j] for j in range(1, n))/(m*m)
        assert proj == (u*(2*x-y)+v*(2*y-x))/m
    return c


def toron_formula(m, q, j):
    gamma = 2*asinh(0.5/m)
    return (sinh(min(j, q)*gamma)/(q*sinh(gamma))
            *sinh((3*m-max(j, q))*gamma)/sinh(3*m*gamma))


def verify_toron():
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    worst = 0.
    cases = 0
    for m in (8, 16, 24, 48, 72, 128):
        for q in sorted({2, 1+m//16, 1+m//8} - {1}):
            cases += 1
            c = toron_exact(m, q)
            worst = max(worst, max(abs(float(c[j])-toron_formula(m, q, j))
                                   for j in range(3*m+1)))
    assert worst < 1.e-13
    print("T2-T9: exact tridiagonal and projection cases", cases,
          "max formula error", worst)

    def profile(t):
        return sinh(3-t)/sinh(3)
    a, b = profile(1), profile(2)
    d0 = 2*(a*a-a*b+b*b)
    ratio_bound = d0/(2*a*a)
    n = 4096
    resistance = fsum(d0/(profile(t)**2+profile(3-t)**2)
                      for t in (.25+(j+.5)/(2*n) for j in range(n)))/(2*n)
    assert resistance < ratio_bound < 1
    print("T6-T7: d0, D_m/d_m limit (q=o(m)), analytic bound, midpoint integral",
          d0, 1.5*d0, ratio_bound, resistance)

    for m in (64, 256, 1024):
        for q in (2, 1+m//8):
            c = toron_solve(m, q, exact=False)
            a1, b1 = c[m], c[2*m]
            den = 2*(a1*a1-a1*b1+b1*b1)
            amp = sinh(q/m)/(q/m)
            assert abs(den/amp**2-d0) < 1./(m*m)
            # The amplitude cancels between the middle slabs and D_m.
            for j in (m//4, m//2, 3*m//4):
                t = j/m
                density = (c[j]**2+c[3*m-j]**2)/den
                target = (profile(t)**2+profile(3-t)**2)/d0
                assert abs(density-target) < 1./(m*m)
    print("T8-T9: six growing-size solves verified")
if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O, this file uses assertions.")
    verify_polynomial()
    verify_pairflow()
    verify_band()
    verify_flux()
    verify_toron()
