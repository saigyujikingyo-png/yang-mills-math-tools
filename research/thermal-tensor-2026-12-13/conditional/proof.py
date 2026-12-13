"""Rational checks of the dual, restarts, dissipation and directional fees."""
import json
from replay import LN2, PI, up_sqrt, UNIT, scores, read
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

SIGNS=(-1,1)


@lru_cache(None)
def logbox(x):
    """Rational inward and outward natural-log estimates."""
    x=F(x)
    assert x>0
    if x<1:
        lo,hi=logbox(1/x)
        return -hi,-lo
    if x>2:
        k=x.numerator.bit_length()-x.denominator.bit_length()
        if x<1<<k:
            k-=1
        a,b=logbox(2)
        c,d=logbox(x/(1<<k))
        return k*a+c,k*b+d
    z=(x-1)/(x+1)
    r=z*z
    y=z
    lo=F(0)
    for j in range(17):
        lo+=2*y/(2*j+1)
        y*=r
    return lo,lo+2*y/(35*(1-r))


def vec(*x):
    return tuple(map(F,x))


def add(x,y):
    assert len(x)==len(y)
    return tuple(a+b for a,b in zip(x,y))


def mul(c,x):
    return tuple(c*a for a in x)


def sub(x,y):
    return add(x,mul(-1,y))


def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))


def sq(x):
    return dot(x,x)


def proj(b,x):
    return mul(dot(x,b)/sq(b),b)


def comp(b,x):
    return sub(x,proj(b,x))


def step(b,l,x):
    return add(proj(b,x),mul(l,comp(b,x)))


def projection_cost():
    U=mul(F(1,7),vec(2,3,6))
    V=mul(F(1,13),vec(4,3,12))
    assert sq(U)==sq(V)==1
    aa=[vec(1,2,1),vec(-1,3,2),vec(2,1,4)]
    count=0
    changed=0
    for ls in product((F(0),F(1,2),F(-1,2),F(1,3),F(-1,3)),repeat=len(aa)):
        f=[U]
        ell=[V]
        rev=U
        for b,l in zip(aa,ls):
            f.append(step(b,l,f[-1]))
        for b,l in reversed(list(zip(aa,ls))):
            ell.insert(0,step(b,l,ell[0]))
            rev=step(b,l,rev)
        H=dot(f[-1],V)
        assert H==dot(U,ell[0]) and abs(H)<=1
        changed+=int(H!=dot(rev,V))
        best=[mul(F(1,2),add(i,j)) for i,j in zip(f,ell)]
        tests=[best]
        for j in (0,1,2):
            w=[mul(j-1,V)]
            for i,b in enumerate(aa):
                w.append(add(w[-1],comp(b,vec(j,1-i,j*i))))
            tests.append(w)
        for k,w in enumerate(tests):
            value=sq(sub(U,w[0]))+sq(sub(V,w[-1]))
            remainder=2*sq(sub(w[-1],best[-1]))
            for i,(b,l) in enumerate(zip(aa,ls)):
                x,y=w[i:i+2]
                assert proj(b,x)==proj(b,y)
                A=sq(comp(b,add(x,y)))
                B=sq(comp(b,sub(x,y)))
                fee=(1-l)*A/(2*(1+l))+(1+l)*B/(2*(1-l))
                assert fee>=0 and fee**2>=A*B
                a=comp(b,sub(x,mul(l,y)))
                assert fee==2*sq(a)/(1-l*l)-sq(x)+sq(y)
                val=sub(a,mul((1-l*l)/2,comp(b,f[i])))
                remainder+=2*sq(val)/(1-l*l)
                value+=fee
            assert value==1-H+remainder
            if k==0:
                assert not remainder
            count+=1
    assert changed>0
    b=add(U,V)
    h=dot(U,V)
    assert step(b,-1,U)==V and dot(V,proj(b,U))==(1+h)/2
    return dict(cost_checks=count,order_changes=changed)


def cut():
    # Two equiprobable layouts and two terminal atoms, asymmetric marginals.
    # Each layout has a different two-dimensional positive conditional root.
    a,b=F(3,5),F(4,5)
    roots=[vec(a,b),vec(b,a)]
    f=[vec(a,b),vec(F(5,13),F(12,13))]
    g=[vec(F(20,29),F(21,29)),vec(b,a)]
    A=dot(*roots)
    val=F(0)
    total=F(0)
    for i in range(2):
        a,b=roots[0][i],roots[1][i]
        assert sq(f[i])==sq(g[i])==1
        x,y=mul(a,f[i]),mul(b,g[i])
        l,r=mul((a+b)/2,f[i]),mul((a+b)/2,g[i])
        assert sq(l)==sq(r)
        D=[z*z-w*w for z,w in zip(l,r)]
        assert sum(D)==0
        val+=sq(sub(x,l))+sq(sub(y,r))
        s=(a-b)/(a+b)
        for u,v,k,t,z in zip(x,y,l,r,D):
            M=(u*u+v*v)/2
            assert u/(1+s)==k and v/(1-s)==t
            assert -u*u/(1+s)**2+v*v/(1-s)**2+z==0
            optimum=u*u/(1+s)+v*v/(1-s)-M+s*z
            total+=optimum
            assert optimum>=u*v-abs(z) and optimum<=M
    assert val==1-A and total==A
    n=0
    for a,b,x,y in product(range(7),repeat=4):
        assert 2*((a-x)**2+(b-y)**2+abs(x*x-y*y))>=(a-b)**2
        n+=1
    return dict(cut_checks=n,optimal_endpoint_affinity=str(A))


def posterior_cost():
    count=0
    for p,e0,e1,alpha in product((F(1,2),F(1,3),F(8,9),F(1,100)),
                               (F(1,2),F(1,4),F(1,40)),
                               (F(1,2),F(1,3),F(1,60)),(F(1,5),F(1,2))):
        atoms=[]
        for u,r0,r1 in product(SIGNS,repeat=3):
            mass=(p if u==1 else 1-p)
            mass*=(e0 if u!=r0 else 1-e0)*(e1 if u!=r1 else 1-e1)
            atoms.append((mass,u,(r0,r1)))
        assert sum(m for m,_,_ in atoms)==1
        eta=2*p-1
        V=1-eta**2
        weights=(alpha,1-alpha)
        theta={}
        w=[]
        for j in (0,1):
            wj=F(0)
            for s in SIGNS:
                part=[(m,u) for m,u,r in atoms if r[j]==s]
                mass=sum(m for m,_ in part)
                t=sum(m*u for m,u in part)/mass
                theta[j,s]=t
                wj+=mass*(1-t*t)
            e=(e0,e1)[j]
            assert V*4*e*(1-e)<=wj<=V
            if p==F(1,2):
                assert wj==4*e*(1-e)
            w.append(wj)
        avg=dot(w,weights)
        paid=F(0)
        root_zero={1:0,-1:0}
        local={(j,s):0 for j in (0,1) for s in SIGNS}
        for m,u,r in atoms:
            dj=[weights[j]*V/avg*(u-theta[j,r[j]]) for j in (0,1)]
            root_zero[u]+=m*(u-eta-sum(dj))
            for j in (0,1):
                paid+=m*dj[j]**2/weights[j]
                local[j,r[j]]+=m*dj[j]
        assert paid==V*V/avg and not any(root_zero.values()) and not any(local.values())
        count+=1
    clips=0
    for B in (1,2,4,17):
        threshold=F(B*B-1,B*B+1)
        assert B*B*(1-threshold)**2==1-threshold**2
        for j in range(1001):
            x=F(j,1000)
            if x>threshold:
                y=B*(1-x)
                assert y*y<=1-x*x<=(y+F(1,2*B))**2
            clips+=1
    return dict(two_channels=count,clip_rows=clips)


def restart():
    # Work with the exact survival probabilities, not a Monte Carlo estimate.
    c=F(1)
    seq=[]
    for j in range(512):
        assert c*c*(j+1)<=1
        seq.append(c)
        c*=F(2*j+2,2*j+3)
    rows=[]
    for p in (F(1,2),F(1,4),F(1,32),F(1,256),F(2,5)):
        q=1-p
        L,U=logbox(1/p)
        M,N=logbox(1/q)
        h0,h1=p*L+q*M,p*U+q*N
        z=up_sqrt(4*p*q)
        # Surviving mass past a cap has mean q^(cap+1)+p^(cap+1).
        er=ez=ek=F(0)
        for j,c in enumerate(seq,1):
            surv=p*q**j+q*p**j
            er+=surv/j
            ez+=surv*c
            ek+=surv
            if j not in (32,128,512):
                continue
            tail=q**(j+1)+p**(j+1)
            assert ek+tail==1
            assert er<=h1 and er+tail/(j+1)>=h0
            zr=4*ez/PI[1]
            assert zr<=z and 4*ez/PI[0]+4*tail*up_sqrt(F(1,j+1))/PI[0]>=z-F(1,UNIT)
            t,u=scores(j)
            assert t*t<=4*j and (u*PI[0])**2<=64*j
            assert (ek+2)<=3
            rows.append([str(p),j,int(er*UNIT),int(zr*UNIT)])
    a,b=scores(1)
    assert a>LN2[1] and b>1  # alternating without independent restarts
    for x in ([],[0],[0,0,1],[1,0],[0,1,2],[0,True]):
        try:
            read({"votes":x})
        except ValueError:
            continue
        raise AssertionError("malformed vote list accepted")
    return dict(censored_h_and_z_1e15=rows,bad_alternating_scores=[str(a),str(b)])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(dict(energy=projection_cost(),mass=cut(),control=posterior_cost(),
                          branches=restart()),indent=2))
