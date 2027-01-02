"""WP1--5. Exact rational small conjugate-resolvent, moments and recurrence tests."""
from fractions import Fraction as F
from math import prod


def check(ok, tag):
    if not ok:
        raise ArithmeticError(tag)


def cheb(m, x, second=False):
    u, v = F(1), (2 if second else 1)*x
    for _ in range(m):
        u, v = v, 2*x*v-u
    return u


def probe(n, g, d, m, moment):
    """WP3 certificate for an exact scalar moment list (monomial error extra)."""
    b, theta = 1-F(g+d,n), 1-F(g,n)
    check(0 < b < theta < 1 and m >= 1 and len(moment) >= m+1, "domain")
    check(all(isinstance(t, (int,F)) for t in moment), "exact moments")
    def Y(p):
        return [s*2/b-t for s,t in zip([0]+p[:-1],p)]
    u = [F(1)]+[F(0)]*m
    v = Y(u)
    for _ in range(1,m):
        u, v = v, [2*s-t for s,t in zip(Y(v),u)]
    return (moment[0]+sum(x*y for x,y in zip(v,moment)))/(1+cheb(m,2*theta/b-1))


def markov(law, m):
    states = [(t,s) for t in law for s in (-1,1)]
    pi = [law[t]/2 for t,_ in states]
    a = sum((1-t)*p for t,p in law.items())
    K = [[int(i==j)*t+(1-t)*(1-u)*pi[j]/a for j,(u,_) in enumerate(states)]
         for i,(t,_) in enumerate(states)]
    check(all(sum(row)==1 and min(row)>0 for row in K), "strict positive rows")
    check(all(pi[i]*v==pi[j]*K[j][i] for i,row in enumerate(K) for j,v in enumerate(row)),
          "detailed balance")
    v=[s for t,s in states]
    out=[]
    for _ in range(m+1):
        out.append(sum(p*s*x for p,(t,s),x in zip(pi,states,v)))
        v=[sum(p*x for p,x in zip(row,v)) for row in K]
    return out


def extremal():
    count = 0
    for n in (16,64,1024):
        b = 1-F(2,n)
        for g in (F(1), F(1,n)):
            theta = 1-g/n
            for nodes in ((1,0),(1,F(1,2),0),(1,F(3,4),F(1,4),0)):
                m = len(nodes)-1
                x = [b*i for i in nodes]
                L = [prod((theta-y)/(z-y) for y in x if y!=z) for z in x]
                E = 2/(1+cheb(m,2*theta/b-1))
                good = {z:q*E for z,q in zip(x,L) if q>0}
                bad = {z:-q*E for z,q in zip(x,L) if q<0}
                bad[theta] = E
                def moments(law):
                    return [sum(p*z**j for z,p in law.items()) for j in range(m+1)]
                moment = moments(good)
                check(moment==moments(bad) and moment[0]==1, "same moments")
                check(markov(good,m)==markov(bad,m)==moment, "same bounded source")
                check(good[b]>=E and probe(n,g,2-g,m,moment)==E, "sharp")
                count += 1
    for m in (4,8,16,32,64):
        n = 1024
        x = F(n, n-2)  # 2 theta/b - 1 for g=1,d=1
        E = 2/(1+cheb(m,x))
        check(probe(n,1,1,m,[(1-F(2,n))**j for j in range(m+1)])==E, "endpoint")
    return count


def recurrence():
    count = 0
    for n in (16,64):
        b = 1-F(2,n)
        for t in (F(0), F(1,3), b,1-F(1,n),F(1)):
            x = 2*t/b-1
            for m in (4,8,16):
                v, defects = [F(1)], []
                for j in range(1,m+1):
                    e = F((-1)**j*j, n**3)
                    defects.append(e)
                    v.append((x if j==1 else 2*x*v[-1]-v[-2])+e)
                err = v[-1]-cheb(m,x)
                check(err==sum(cheb(m-j,x,True)*e for j,e in enumerate(defects,1)),
                      "forced Chebyshev identity")
                check(abs(err)<=cheb(m,2/b-1)*sum((m-j)*abs(e) for j,e in enumerate(defects)),
                      "stability")
                count += 1
    return count


# Exact Gaussian rational arithmetic for the WP2 complex shift.
def plus(*aa):
    return tuple(sum(v) for v in zip(*aa))


def scale(a,k):
    return (a[0]*k,a[1]*k)


def mul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def norm2(a):
    return a[0]**2+a[1]**2


def inv(a):
    return scale((a[0],-a[1]),F(1)/norm2(a))


def shifted():
    n, delta = 32, F(1,2)
    count = 0
    # T=t uu* on the complement of an independent vacuum. Source e_Q.
    for energy in (0,F(1,n),F(1,2),1,2):
        t=1-F(energy,n)
        A,B,D=[t*F(i,25) for i in (16,12,9)]
        for k in (1,2,4):
            h=F(1,2*k)
            total=0
            for j in range(k):
                c=(2*j+1)*h
                s=(1-c/n,-h/n)
                R=inv(plus(s,(-D,0)))
                Z=scale(plus(s,(-A,0),scale(R,-B*B)),n)
                phi=scale(R,B)
                exact=mul(inv(Z),phi)
                q=mul(R,plus(scale(exact,B),(F(1,n),0)))
                weight=h*h*(norm2(exact)+norm2(q))
                check(weight==F(9,25)*h*h/((energy-c)**2+h*h)
                      +F(16,25)*h*h/((n-c)**2+h*h), "Poisson")
                total+=weight
                r=1-F(1,n)
                alpha=r-delta
                m=1
                while n*(delta/r)**m/alpha > h/2:
                    m += 1
                M=[F(1)]+[A*t**i for i in range(m+1)]
                w=[F(0)]+[B*t**i for i in range(m)]
                Fret=[F(0)]
                src=[w[0]]
                for i in range(1,m+2):
                    Fret.append(M[i]-sum(Fret[a]*M[i-a] for a in range(1,i)))
                    if i<=m:
                        src.append(w[i]-sum(Fret[a]*w[i-a] for a in range(1,i+1)))
                        check(src[i]==B*D**(i-1), "source deconvolution")
                sp=[(F(1),F(0))]
                for _ in range(m):
                    sp.append(mul(sp[-1],inv(s)))
                Zm=scale(plus(s,*[scale(y,-Fret[i+1]) for i,y in enumerate(sp)]),n)
                phim=plus(*[scale(y,src[i]) for i,y in enumerate(sp)])
                p=mul(inv(Zm),phim)
                check(norm2(inv(Zm))<=4/(h*h),"truncated inverse")
                check(norm2(plus(Z,scale(Zm,-1)))<=(n*(delta/r)**m/alpha)**2,"tail")
                # WP5: deliberately corrupt real components of arbitrary trial coefficients.
                y=[plus((w[i],0),scale(mul(s,p),-n*M[i]),scale(p,n*M[i+1]))
                   for i in range(m+1)]
                a=[plus((src[i],0),scale(p,n*Fret[i+1])) for i in range(m+1)]
                a[0]=plus(a[0],scale(mul(s,p),-n))
                check(norm2(plus(*map(mul,a,sp)))==0,"candidate equation")
                a=[plus(x,(F((-1)**i,1000),0)) for i,x in enumerate(a)]
                defects=[plus(y[i],*[scale(a[i-l],-M[l]) for l in range(i+1)])
                         for i in range(m+1)]
                check(all(x[1]==0 for x in defects),"real defects")
                budget=(1+1/r+1/(r*alpha))*sum(abs(x[0])/r**i for i,x in enumerate(defects))
                check(norm2(plus(*map(mul,a,sp)))<=budget**2,"posterior")
                count+=1
            check(F(9,25)*int(energy<=1)<=2*total<=8*F(9,25)*int(energy<=F(3,2))+F(2,k),
                  "window sum")
    return count


if __name__=="__main__":
    print("WP1-WP5 PASS |",shifted(),"complex shifts |",extremal(),
          "sharp indistinguishable pairs |",recurrence(),"recurrence trials")
