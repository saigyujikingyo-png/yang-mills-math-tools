"""Entry point for exact interval-end certificates and independent cross-checks."""
from fractions import Fraction as F
from costs import estimate,bessel
from sharp import sharp,matched,strengthened
from audit_pairs import short_graphs
from verify import cycles,directed,theta,mixed_entries


def check_result(method,b,left,right,p):
    hs0,hs1,purity=method(F(b))
    assert hs0<=F(left) and hs1<F(right) and purity>F(p)
    print(method.__name__,'beta <=',b,'HS0 <=',left,'HS1 <',right,'purity >',p,flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to enable integer checks.')
    a,b=F('.82222470'),F('.82222472')
    assert 5*bessel(2,a)[1]<bessel(1,a)[0]
    assert 5*bessel(2,b)[0]>bessel(1,b)[1]
    mixed_entries()
    theta()
    cycles()
    for nu in range(8):
        directed(F(7,41),nu)
    print('theta, torus geometry, and sparse 384-arc checks passed',flush=True)
    short_graphs()
    print('deletion moments, all closed graphs through length 8 passed',flush=True)
    check_result(estimate,'.706','.002062656','.167991255','.94457879')
    check_result(sharp,'.726','.002605710','.134255933','.96356465')
    check_result(sharp,'.736','.002923699','.164610654','.94614243')
    check_result(matched,'.755','.003628277','.143511358','.95806651')
    check_result(matched,'.760','.003838162','.158441959','.94934017')
    check_result(matched,'.762','.003925229','.164965452','.94530311')
    check_result(strengthened,'.770','.004292168','.155618380','.95075411')
    check_result(strengthened,'.773','.004437821','.165650211','.94455748')
    print('variance65 checks passed')


if __name__=='__main__':
    main()
