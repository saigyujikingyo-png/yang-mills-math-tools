"""Exact interval quadrature and finite Gaussian examples for the channel bound."""
from fractions import Fraction as Q
from math import comb,prod
from itertools import product


def multiplier(k,u,cells=256):
    """Right-endpoint lower bound on the cost of the unweighted time average."""
    if k<1 or u<=0 or cells<1:raise ValueError('positive thresholds required')
    u=Q(u)
    mesh=sum(Q(i,cells)*(1+u*Q(cells-i,i))**(1-k) for i in range(1,cells+1))/cells
    bounds=[k*u/mesh,2*k*u,k*(k-2)*u*u]
    if u>=1:bounds.append(k*(k+1)*u)
    return max(bounds)


def exact_rate(x,us):
    return sum(v*prod(1+x*w for i,w in enumerate(us) if i!=j)
               for j,v in enumerate(us))


def fill_rate(x,us):
    U,m=sum(us),max(us)
    if m==0:return Q(0)
    r=U//m
    z=U-r*m
    return r*m*(1+x*m)**(r-1)*(1+x*z)+z*(1+x*m)**r


def times(lo,hi,d):
    return (hi**(d+1)-lo**(d+1))/((hi-lo)*(d+1))


def directed(k,b,band):
    """Independent pairs with density exp(-(X²+bY²)/2+XY), product source."""
    b=Q(b)
    assert b>1
    rho=1/b
    loss=1-rho**k
    # Given Y, s is a product of k normalized coordinates of X.
    # Given X, use Y=X/b+independent N(0,1/b) to expand h_t.
    a=band
    c=1-band
    def cost(j,u):
        if a:
            return 2*j*u*(1-2*a)*(1+u*a/(1-a))**(j-1)
        return multiplier(j,u,cells=32)
    recovered=[Q(0),Q(0)]
    for j in range(1,k+1):
        y=sum(comb(k-j,l)*(-1+rho)**l*times(a,c,j+l) for l in range(k-j+1))
        x=times(a,c,j)
        nx=comb(k,j)*x*x*(1-rho)**j*rho**(k-j)
        ny=comb(k,j)*y*y*(rho*(1-rho))**j
        recovered[0]+=cost(j,Q(1))*nx
        recovered[1]+=cost(j,b)*ny
    assert 0<sum(recovered)<=loss
    for t in (Q(1,8),Q(1,4),Q(1,2),Q(4,5),Q(9,10)):
        theta=rho+(1-rho)*t
        noise=(1-rho)*t*(1-t)
        terms=[comb(k,j)*noise**j*(theta-noise)**(k-j) for j in range(k+1)]
        slope=k*(1-rho)*theta**(k-1)
        assert sum(terms)==theta**k
        assert sum(j*v for j,v in enumerate(terms))==t*(1-t)*slope
        ax=ay=Q(0)
        for j in range(1,k+1):
            nx=comb(k,j)*t**(2*j)*(1-rho)**j*rho**(k-j)
            ny=comb(k,j)*(1-t)**(2*j)*(rho*(1-rho))**j*(rho*(1-t)+t)**(2*(k-j))
            ax+=j/t*(1/t)**(j-1)*nx
            ay+=j*b/(1-t)*(1+b*t/(1-t))**(j-1)*ny
        assert ax==t*slope and ay==(1-t)*slope
    return sum(recovered)/loss


def verify():
    total=0
    for k in range(1,6):
        for us in product(map(Q,('0','1/10','1','3')),repeat=k):
            for x in map(Q,('1/3','1','10')):
                assert exact_rate(x,us)>=fill_rate(x,us)
                total+=1
    rates=[directed(k,b,t) for k in range(1,13)
           for b in (Q(5,4),Q(2),Q(6))
           for t in (Q(0),Q(1,4),Q(1,3))]
    assert exact_rate(10,(Q(1),Q(1),Q(1,10)))==Q(561,10)<Q(21,10)*(1+10*Q(11,20))**2
    assert multiplier(4,Q(1))==20
    angular={}
    for u in (Q('4.256330914043'),Q('4.230820320251')):
        angular[str(u)]={str(k):int(multiplier(k,u)*10000) for k in (1,2,4,8)}
    return {'heterogeneous_rows':total,'product_tables':len(rates),
            'raw_integrand_checks':5*len(rates),'lte_one':max(rates)<=1,
            'joint_uniform_lower_x10000_floor':angular}


if __name__=='__main__':print(verify())
