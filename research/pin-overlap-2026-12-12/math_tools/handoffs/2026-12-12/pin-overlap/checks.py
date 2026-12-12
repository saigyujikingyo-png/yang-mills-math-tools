"""Exact angular, finite-type, table and rank checks. Flat model recorded separately."""
from fractions import Fraction as Q
import sympy as sp
from sympy import Matrix as M, Rational as F, eye, diag
from scipy.special import ive


def jets():
    a=M([[0,0,0],[0,0,-1],[0,1,0]])
    b=M([[0,0,1],[0,0,0],[-1,0,0]])
    c=M([[0,-1,0],[1,0,0],[0,0,0]])
    i=M([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    j=M([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    roots={'SO3':[a,b,c],'SU2':[i,j,i*j]}
    result={}
    for group,basis in roots.items():
        assert all(g.T==-g for g in basis)
        jet=basis+[g*h for g in basis for h in basis]
        def rank(v):
            return M.hstack(*(g.reshape(g.rows**2,1) for g in v)).rank()
        d=rank(jet)
        assert rank(jet+[g*h for g in jet for h in basis])==d
        result[group]=[rank(basis),d]
    assert result=={'SO3':[3,9],'SU2':[3,4]}
    return result


def algebra():
    H,t,a=sp.symbols('H t a')
    s=1-t*t
    def coeff(f):
        return 3+H*t+(5*t-H*s)*f-s*(sp.diff(f,t)+f*f)
    f=-H/5+2*H**2*t/75+2*H**3*s/875
    assert sp.factor(coeff(f)-(3+2*H**2/15-H**4*s*(6*s/4375+(2*t/75+2*H*s/875)**2)))==0
    assert sp.factor(coeff(a-1/(1+t))-(H+1/(1+t)+a*(2+3*t)-a*(H+a)*s))==0
    for k in range(1,23):
        x=sp.symbols('x')
        mon=((1-t)/2)**k
        actual=(-s*sp.diff(mon,t,2)-(H*s-5*t)*sp.diff(mon,t)+(3+H*t)*mon).subs(t,1-2*x)
        desired=-k*(k+F(3,2))*x**(k-1)+((k+1)*(k+3)+(2*k+1)*H)*x**k-2*H*(k+1)*x**(k+1)
        assert sp.expand(actual-desired)==0
    u=sp.symbols('u',positive=True)
    R=sp.sqrt(F(25,4)+u**2)
    l=u/(F(3,2)+R)
    assert sp.simplify((1-3*l/u-l*l-sp.diff(l,u))*(F(3,2)+R)**2-F(5,2)+25/(4*R))==0
    return {'angular_monomials':22,'angular_witness_identities':2,'riccati_comparisons':1}


def determinant():
    # Exact arithmetic, noncommuting rotations. Contractions need not commute
    # with either endpoint's basis or the compressed response.
    turns=[M([[3,-4,0],[4,3,0],[0,0,5]])/5,
           M([[13,0,0],[0,5,-12],[0,12,5]])/13,
           M([[8,0,-15],[0,17,0],[15,0,8]])/17]
    n=0
    for tag in range(9):
        w=eye(3)
        det_ratio=1
        for i in range(1,6):
            u=turns[(i+tag)%3]
            c=u*diag(F(1,2+tag),F(i,i+1),1)*u.T
            v=w*c.inv()
            old=w.inv().T*w.inv()
            new=v.inv().T*v.inv()
            assert v.T*new*v==eye(3)
            assert w.T*(old-new)*w==eye(3)-c*c
            k=diag(1,2,3)
            assert k*c!=c*k
            r=v.inv().T*k*v.inv()
            avg=(v+w)/2
            assert 4*(avg.T*r*avg).trace()==(k*(eye(3)+c)**2).trace()
            assert 4*(avg.T*r*avg).trace()>=4*(old.inv()*r).trace()
            det_ratio=det_ratio/c.det()**2
            assert det_ratio*new.det()==1
            w=v
            n+=1
    return n


def bits(k):
    q=k.bit_length()-1
    if k==2**q:
        return Q(q),Q(q)
    def log_rational(x):
        y=(x-1)/(x+1)
        a=sum(2*y**(2*i+1)/(2*i+1) for i in range(24))
        return a,a+2*y**49/(49*(1-y*y))
    l,h=log_rational(Q(k,2**q))
    u,v=log_rational(Q(2))
    return q+l/v,q+h/u


def neutral():
    # Jensen's bound for the pre-truncated parity family and its free orbits.
    w=15*9**15*6**15*5
    out={}
    for L in (4,6):
        V=L**3
        raw=2*V-2+Q(V,32)*bits(w)[0]
        eg=(2*V-2+bits(999*4)[0]-bits(1000*48*V)[1]
            +Q(V,32*999)*(1000*bits(w)[0]-32*bits(15)[1]))
        assert raw>(311 if L==4 else 1054) and eg>(301 if L==4 else 1043)
        out[str(L)]=[int(raw*100000),int(eg*100000)]
    return out


def flat():
    rows=[]
    for m in (4,16,64,256,1024):
        beta=m**2
        r=ive(2,beta)/ive(1,beta)
        assert r>=beta/(1.5+(6.25+beta*beta)**.5)
        loss=(1-r**(2*m))/4
        capture=3*sum(r**(2*i) for i in range(1,m))/((3+2*beta*r+2*beta)*loss)
        assert 0<capture<1 and (not rows or capture>rows[-1][1])
        rows.append([m,round(float(capture),7)])
    assert rows[-1][1]>.998
    return rows


def verify():
    return {'jets':jets(),'identities':algebra(),'noncommuting_reverse_frames':determinant(),
            'neutral_rank_log2_lower_x100000':neutral(),'electric_flatness_example':flat()}


if __name__=='__main__':
    print(verify())
