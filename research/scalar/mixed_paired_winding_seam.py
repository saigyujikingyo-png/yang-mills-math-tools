"""Rational four-dimensional purity lower certificates for the retained winding seam."""
from fractions import Fraction as F
from math import factorial


def bessel(n,x,terms=34):
    h=x/2
    term=h**n/factorial(n)
    total=term
    for k in range(1,terms+1):
        term*=h*h/(k*(n+k))
        total+=term
    ratio=h*h/((terms+1)*(n+terms+1))
    assert ratio<1
    return total,total+term*ratio/(1-ratio)


def ceil_grid(q,scale):
    return F(-((-q.numerator*scale)//q.denominator),scale)


def lower(beta,length,cycles):
    grid=10**27
    den=bessel(1,beta)[0]
    cut=9
    total=F(1)
    for d in range(2,cut+1):
        t=d*d*(bessel(d,beta)[1]/den)**length
        if d==cut:
            ratio=F((d+1)**2,d*d)*(beta/(2*(d+1)))**length
            assert ratio<1
            t/=1-ratio
        total+=ceil_grid(t,grid)
    p=1/total**(2*cycles)
    return F(p.numerator*10**15//p.denominator,10**15)


def restored_lower(anchor,L,c):
    """Alternating cubic truncation is a rational lower bound on exp(-x), x>=0."""
    t=6*c/L
    assert 0<=t<1
    exponent=4*c*c+F(L*L,6)*t**4/(1-t)
    bound=anchor*(1-exponent+exponent**2/2-exponent**3/6)
    return F(bound.numerator*10**12//bound.denominator,10**12)


def chain_example(L,beta,b,c):
    """Use log(1+eta)<=eta, with exact rational bounds and v=c/sqrt(VK)."""
    V=L**3;K=16*b
    assert b<=2*L
    q=1/(1+F(3,2)/beta)
    def eta(j):
        z=q**min(j,4096)
        return (1+z)/(1-z)**3-1
    exponent=L**2*eta(2*L)+F(8*V,K)*eta(b)+c*c/2
    x=ceil_grid(exponent,10**17)
    bound=1-x+x*x/2-x**3/6
    return F(bound.numerator*10**12//bound.denominator,10**12)


def flat_kernel_log10_floor(L,beta,v):
    r=lambda x:bessel(2,x)[0]/bessel(1,x)[1]
    # Round each ratio down before taking the integer power.
    def down(x):return F((x.numerator*10**15)//x.denominator,10**15)
    one=1+4*down(r(beta))**2*down(r(v))**2
    value=one**(L**3//4)
    n=0
    bound=1
    while value.numerator>=10*bound*value.denominator:
        bound*=10;n+=1
    return n


def verify_graph(L):
    assert L>=8 and L%4==0
    def color(x,y,z): return (z+(x+y)//2)%2
    graph={}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                u=(x,y,z);graph[u]=[]
                for i in range(3):
                    for sign in (-1,1):
                        v=list(u);v[i]=(v[i]+sign)%L;v=tuple(v)
                        if color(*u)==color(*v):graph[u].append(v)
                assert len(graph[u])==2
    pending=set(graph)
    component={}
    lengths=[]
    while pending:
        u=pending.pop();stack=[u];n=0
        while stack:
            p=stack.pop();n+=1;component[p]=len(lengths)
            for v in graph[p]:
                if v in pending: pending.remove(v);stack.append(v)
        lengths.append(n)
    assert lengths==[2*L]*(L*L//2)
    multiplicities={}
    for u in graph:
        for i in range(3):
            v=list(u);v[i]=(v[i]+1)%L;v=tuple(v)
            if color(*u)!=color(*v):
                pair=tuple(sorted((component[u],component[v])))
                assert pair[0]!=pair[1]
                multiplicities[pair]=multiplicities.get(pair,0)+1
    assert len(multiplicities)==L*L and set(multiplicities.values())=={2*L}
    deg=[0]*len(lengths)
    for i,j in multiplicities:
        deg[i]+=1;deg[j]+=1
    assert set(deg)=={4}
    return len(lengths),sum(lengths)


if __name__=="__main__":
    for L,beta in [(12,F("2.299188")),(24,F("2.510363"))]:
        k,edges=verify_graph(L)
        anchor=lower(beta,2*L,k)
        positive=restored_lower(anchor,L,F(1,10))
        assert positive>F(96,100)
        print(L,"edges",edges,"cycles",k,"length",2*L,
              "zigzag",format(float(anchor),".15f"),
              "all straight",format(float(lower(beta,L,L**2)),".15f"),
              "tube trees",format(float(lower(beta,L,(L//2)**2)),".15f"),
              "positive restored",format(float(positive),".12f"))
        print("flat kernel at ordinary coupling exceeds 10^",flat_kernel_log10_floor(L,beta,beta))
    for L,beta,b in [(1024,F(4),192),(65536,F(8),512)]:
        p=chain_example(L,beta,b,F(1,4))
        assert p>F(9692,10000)
        print("finite chain bound",L,beta,b,format(float(p),".12f"))
