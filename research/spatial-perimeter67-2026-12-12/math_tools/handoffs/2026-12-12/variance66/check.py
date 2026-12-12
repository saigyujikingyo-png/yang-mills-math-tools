"""Pure Python verification of the original-coupling four-cube certificate."""
from pathlib import Path
from time import monotonic
from itertools import product
from mag import F,end,upper,normalized,sqrtceil,ceilq
from walks import V,kernel
from visits import series,penalty
from short import check_short
from budgets import costs,N
from cover import total,CUTS
from stars import rare,residual,factors

B=F('.826')


def tail(b,limit=126):
    t,gamma,e=end(b)
    rho=gamma*e*e
    assert 0<rho<1 and t*rho<F(1,5)
    base=series(0,(),limit)[0]
    first=series(0,(0,),limit)[0]
    sums=[0]*len(base)
    for c in product(range(3),repeat=3):
        if sum(c):
            row=series(0,(0,V.index(c)),limit)[0]
            sums=[a+v*2**c.count(1) for a,v in zip(sums,row)]
    raw=kernel(t*rho,0)[0]
    val=F(0)
    for j,(z,s,r) in enumerate(zip(base,first,sums)):
        raw-=z*(t*rho)**(2*j)
        if j>=N:
            n=2*j-64
            row=(z,n*z+64*s,n*n*z+64*((2*n+1)*s+r))
            val+=penalty(row,2*j,rho)*t**(2*j)
    assert raw>=0
    return ceilq((val+raw*rho**(-64))*upper(b)[2])


def read(b):
    path=Path(__file__).with_name("cover_"+str(int(10**5*b))+".txt")
    result={}
    for line in path.read_text(encoding='ascii').splitlines():
        n,m,*w=map(int,line.split())
        assert (n,m) not in result
        result[n,m]=w
    return result


def show(label,*vals):
    print(label,*[f"{float(x):.12f}" for x in vals],flush=True)


def verify(b=B,U=F('.1702'),target=F('.94448753')):
    assert __debug__
    start=monotonic()
    show('beta, t, gamma, e',b,*end(b))
    short=check_short(b)
    show('both short',short)
    rows=costs(b)
    print('integer moments prepared',round(monotonic()-start,2),flush=True)
    # Both end points reuse the integer file. All constraints are tested at the current b.
    pairs,face,p,q=total(b,rows,read(B))
    print('exact envelope comparisons',p,q,flush=True)
    show('pairs and face',pairs,face)
    tilts=[rare(b,k,s-1) for k,s in CUTS]
    show('sparse disagreement',*tilts)
    head=ceilq(pairs+face+short+sum(tilts))
    last=tail(b)
    mu=normalized(b)
    delta=residual(b)
    show('head squared, tail, normalization, residual',head,last,mu,delta)
    charged=(sqrtceil(head)+last)/mu
    assert 0<delta<1
    margin=U-delta*sqrtceil(1+U*U)-charged
    show('root margin',margin)
    assert margin>0
    pmin=(1+U**2)**(-2)
    show('purity',pmin)
    assert pmin>target
    print('endpoint accepted',round(monotonic()-start,2),flush=True)


if __name__=='__main__':
    from start import strong,growth
    verify()
    growth('.94448753',290,'.0647',849)
    strong(verify)
    print('variance66 checks passed')

