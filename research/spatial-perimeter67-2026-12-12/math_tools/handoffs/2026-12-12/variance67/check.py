"""Cold replay of the ordinary-coupling proof and short-box obstruction."""
from pathlib import Path
from time import monotonic
from math import comb
from interpolate import F,end,ceilq,sqrtceil,high_order
from colors import clique,profiles
from project import shortcost
from envelope import CUTS,active,total
from stars import residual,factors
from budgets import MASKS,repeat
from visits import exact
from start import run as axis
from wind import run as obstruction

B=F('.87')
CUT=32


def read():
    cert={}
    for row in Path(__file__).with_name('grid_87000.txt').read_text(encoding='ascii').splitlines():
        n,m,*w=map(int,row.split())
        assert (n,m) not in cert
        cert[n,m]=w
    return cert


def rare(b,cut):
    # STARS (B5), only the s>=10, S=0 event, with the paid first side n<cut.
    assert CUTS==((10,1),)
    scale,sigma,tau=factors(b,F(0))
    t,gamma,e=end(b)
    Q=F(profiles(b)[0][0],10**16)
    x=gamma*tau
    y=sqrtceil(x)*e
    assert sigma<y and 0<x<1
    total=F(0)
    for n in range(10,cut,2):
        i=n//2
        raw=sum(comb(3,h.bit_count())*exact(h)[0][i][0] for h in MASKS)
        correction=0
        if n>10:
            R=sum(comb(3,h.bit_count())*repeat(h)[i][0] for h in MASKS)
            correction=x*R*(sigma**10*y**(n-10)-sigma**n)/(n-10)
        total+=t**n*(sigma**n*raw+correction)
    return ceilq(2*Q*scale*total)


def show(name,*vals):
    print(name,*[f'{float(x):.13f}' for x in vals],flush=True)


def run():
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    start=monotonic()
    obstruction()
    clique()
    b=B
    t,g,e=end(b)
    show('beta, t, gamma, e',b,t,g,e)
    high=high_order(b,CUT,True)
    short=shortcost(b,True)
    cert=read()
    rows=active(b,CUT)
    pairs,mixed,p,q=total(b,rows,cert)
    print('integer envelope cases',p,q,flush=True)
    assert (p,q)==(259648,3468)
    close=rare(b,CUT)
    show('short, mixed, pairs, exceptional, high',short,mixed,pairs,close,high)
    H=ceilq(short+mixed+pairs+close+high)
    mu=1+768*t**6
    assert 4>6144*t**6
    delta=residual(b)
    show('H, mu, delta',H,mu,delta)
    witness=F('.17087')
    slack=witness-delta*sqrtceil(1+witness**2)-sqrtceil(H)/mu
    lower=(1+witness**2)**(-2)
    assert 0<delta<1 and slack>0 and lower>F('.94406')
    show('R, slack, purity',witness,slack,lower)
    out,paid=axis(4,280,'.94406',None)
    assert out>4*F('.04827') and paid==819
    print('variance67 checks passed',round(monotonic()-start,2),flush=True)


if __name__=='__main__':
    run()
