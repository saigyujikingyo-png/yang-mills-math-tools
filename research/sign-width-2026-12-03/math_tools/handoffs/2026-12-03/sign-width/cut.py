"""Recheck seven-link likelihood, signs, and the finite-volume contact floor."""
from bounds import Q, ex, z, rows, betas, pi, down, report
from math import comb
from itertools import combinations, product

def sides(n):
    def shift(x, i):
        return tuple((v+(j==i))%n for j,v in enumerate(x))
    def face(x,i,j):
        return {(x,i),(x,j),(shift(x,j),i),(shift(x,i),j)}
    o=(0,0,0)
    x=(shift(o,2),0)
    y=(o,1)
    t=face(o,0,2)
    u=face(o,1,2)
    assert len(t|u)==7 and x in t-u and y in u-t
    ps=[face(p,i,j) for p in product(range(n),repeat=3)
        for i,j in combinations(range(3),2)]
    assert not any(x in a and y in a for a in ps)
    return sum(map(len,[a for a in ps if (t|u)&a]))//4

def sign(m):
    return (0,1,0,-1)[m%4]

def audit():
    b=Q(49,50)
    t=b+Q(1,1000)
    assert t/(1-t*t)+16/Q('.19') < 120 and 1-t*t>Q('.19')**2
    assert (Q('.99')/Q('7.1'))**2+Q('.99')**2<1
    assert (1+Q('.071')/Q('.19'))*ex(Q('1.3'))[1]<8
    assert 8*2*Q(1,10)**15/Q('.9') < Q(2,10**14)
    assert Q('.12')*ex(Q('.12'))[1]<Q('.14')
    count=0
    for m in range(2,130,2):
        sg=(-1)**(m//2+1)
        assert sg*(Q(sign(m-1),m-1)-Q(sign(m+1),m+1))/2==Q(m,m*m-1)
        for j in range(m-1):
            assert sum(comb(j,i) for i in range(j+1) if abs(j-2*i) in (m-1,m+1))==0
            count+=1
    assert (-1)**9==-1
    var=2*ex(Q('.12'))[1]
    out=[]
    for beta,c1floor in zip(betas,(Q('8.8816e-9'),Q('4.5200e-9'))):
        a,r,c=rows(beta)
        assert c>c1floor and 6*beta<16 and 12*beta<31
        kappa=ex(6*beta)[1]/z(6*beta)[0]
        assert kappa<76
        tail=kappa*8*Q(14143,10000)*(1-b)*Q('0.14143')/(3*pi()[0])
        assert Q('0.14143')**2>1-b and Q(14143,10000)**2>2 and tail<Q(1,2)
        assert 6*beta<16 and ex(31)[1]*20<10**15
        # True conditional density integrated at t=u. Fields length at most 6 beta.
        floor=8*(b-b**3/3)/(pi()[1]**2*z(6*beta)[1]**2)
        response=2*Q(16,255)*Q('.86')*c1floor-Q(2,10**14)
        finite=Q(1,1000)*floor*response**2/var
        infinite=(1-tail)**2/1960*response**2/var**2
        assert response>0 and floor>Q('2e-10')
        assert finite>Q('2e-32') and infinite>Q('1e-23')
        assert Q('4e-9')**2*Q('1e-18')/1200>Q('1e-38')
        assert Q('4e-9')**2/(8000*3*1200)>Q('5e-25')
        out.append(dict(beta=str(beta),C1=down(c,15),R7=down(r**7,13),
                        contact=down(floor,16),response=down(response,16),
                        finite=down(finite,37),infinite=down(infinite,28)))
    report(dict(links=7,orthogonal_moments=count,sign=-1,
                touched={n:sides(n) for n in (4,5,6,8,12)},rows=out))

if __name__=='__main__':
    audit()
