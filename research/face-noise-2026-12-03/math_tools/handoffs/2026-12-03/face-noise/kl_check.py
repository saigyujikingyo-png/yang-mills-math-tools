"""Check the three-law identity by direct SU(2) character integration, not Wilson data."""
from math import cos, log, pi, sin


def loop(zfun, r, tau):
    # Haar coordinate of the closed product, Gauss-Chebyshev of the second kind
    mu=[(cos(pi*j/49),2*sin(pi*j/49)**2/49) for j in range(1,49)]
    norm=1+tau*tau/4
    def char(s):
        z,a,da=zfun(s)
        b=1-4*a/s if s else 0.
        db=4*(a/s-da)/s if s else 0.
        return z,a,da,b,db
    zr,ar,_,br,_=char(r)

    def derivative(s):
        z,a,da,b,db=char(s)
        x,dx=tau*a*ar**3,tau*da*ar**3
        y,dy=tau**2*b*br**3/norm,tau**2*db*br**3/norm
        K=W=0.
        for u,w in mu:
            v=u*u-.25
            rho=1+x*u
            p=1+2*x*u/norm+y*v
            ds,dp=dx*u,2*dx*u/norm+dy*v
            K+=w*(ds*(2+log(rho*rho/p))-rho*dp/p)
            gr=ds/rho
            gp=dp/p
            hr=x/rho/s
            hp=(2*x/norm+2*y*u)/p/s
            W+=w*rho*(gr*gr+(gr-gp)**2+(1-u*u)*(hr*hr+(hr-hp)**2))
        return 4*K,4*(s/r)**3*(z/zr)**2*W
    n=768
    direct=derivative(r)[0]
    via=sum((1 if j==n else (2 if j%2==0 else 4))*derivative(r*j/n)[1] for j in range(1,n+1))*r/(3*n)
    assert direct>0 and abs(via/direct-1)<2e-8,(r,tau,direct,via)
    return [r,tau,float('%.10g'%direct),float('%.10g'%via)]


def check(zfun):
    return [loop(zfun,r,tau) for tau in (.25,.75) for r in (.5,1,2,4,8)]

