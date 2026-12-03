"""Rational checks for the matching, extra bond, prefix, and signed moment guards."""
from fractions import Fraction as F
from itertools import product, combinations
import math, json
from floors import ROOT, HERE, show

def path():
    a=F(137,600); L=50000000
    assert 2*a-a*a>F(63,100)**2
    assert F(137,100)+F(1,200)==F(11,8)
    deriv=F(137,50)-1-F(100,63)-F(463,3600)
    assert deriv>0
    moves=22*2*6*200**2
    assert moves==10560000 and 2*(2*moves+5)+4<L
    assert sum(F(42**j,math.factorial(j)) for j in range(101))>512*L*L
    assert F(8,3)*F(7,22)**3>F(1,16)
    assert (F(57,53)**171)/(1-F(228,100000))<504**2
    assert F('18.24')*(40+F(1,4))==F('734.16')
    # r = 0.19 in the restricted cap and both one-neighbour conditionals
    assert 1/(F('5.7')-1/F('4.7'))<F('.19')
    assert 2*F('.19')**2/(1-F('.19')**2)<F('.274')**2
    assert F('.274')+3*(F(2,10**6)+F(1,10**12-1))<F('.275')
    assert (1-F('.275')**2)*(1-F('.002'))>F('.91')
    return dict(moves_per_side=moves,path_cap=L,derivative_slack=str(deriv),
                barrier="11/8",constant_log=54,crossover_vs_previous=64)

def crystal(L):
    anchors=list(product(range(0,L,4),repeat=3))
    vertices=[(x,y,(z+t)%L) for x,y,z in anchors for t in (0,1)]
    for i,x in enumerate(vertices):
        for j,y in enumerate(vertices[:i]):
            dist=sum(min(abs(a-b),L-abs(a-b)) for a,b in zip(x,y))
            assert (dist==1)==(i//2==j//2)
    def shift(x,i):return tuple((v+(i==k))%L for k,v in enumerate(x))
    columns={(x,2) for x in anchors}
    supports=set()
    hits=0
    for i in (0,1):
        for b in product(range(4),repeat=3):
            block=set()
            for a in anchors:
                x=tuple(u+v for u,v in zip(a,b))
                block.update(((x,i),(x,2),(shift(x,2),i),(shift(x,i),2)))
            assert len(block)==4*len(anchors)
            assert len(block&columns) in (0,len(anchors))
            hits+=bool(block&columns)
            supports.add(frozenset(block))
    assert len(supports)==128 and hits==4
    return dict(box=L,m=len(anchors),terms=len(supports),hits=hits,
                limit_U_over_norm=str(F(len(anchors),32)),
                limit_J1_over_U=str(1-F(1,len(anchors))))

def cartan(L):
    # Integer exponents mod four, all links in a common Cartan circle.
    def step(x,i,d):return tuple((u+d*(j==i))%L for j,u in enumerate(x))
    def link(x,i):return (0,x[0],x[0]+x[1])[i]%4
    def flux(x,i,j):
        return (link(x,i)+link(step(x,i,1),j)-link(step(x,j,1),i)-link(x,j))%4
    count=0
    for x in product(range(L),repeat=3):
        for i in range(3):
            for j in range(3):
                if i==j:continue
                t=flux(x,i,j)
                assert t==(1 if i<j else 3)
                assert (t+flux(step(x,j,-1),i,j))%4==2
                count+=1
    assert F(2,3)*F(22,7)**2<7
    return count

def orders():
    checks=0
    for r in range(1,65):
        for j in range(1,257):
            q=j*(j-1)//2
            assert (2*r-1)*max(0,j-r)<=q
            assert 2*r*j-2*q<=r*(r+1)
            if j in (r,r+1):assert 2*r*j-2*q==r*(r+1)
            if j in (2*r,2*r-1):assert q==(2*r-1)*max(0,j-r)
            checks+=1
    # Conditional binary posterior. R = pure two-coordinate interaction.
    count=0
    for a,b,c,d in product(range(1,5),repeat=4):
        prob=[F(v,a+b+c+d) for v in (a,b,c,d)]
        corr2=F((a*d-b*c)**2,(a+b)*(a+c)*(c+d)*(b+d))
        assert corr2<1
        for x,y,h in ((1,-1,2),(3,4,-3),(2,0,1)):
            f=[h*(-1)**(i+j)+x*i+y*j for i,j in product((0,1),repeat=2)]
            def D(k):
                return [(f[i]-f[i^k])*prob[i^k]/(prob[i]+prob[i^k]) for i in range(4)]
            def dot(g,v):return sum(p*u*w for p,u,w in zip(prob,g,v))
            i,j=D(1),D(2)
            R=(f[0]-f[1]-f[2]+f[3])**2/sum(1/p for p in prob)
            assert (dot(i,j)-R)**2==corr2*(dot(i,i)-R)*(dot(j,j)-R)
            count+=1
    m=8;J=256
    beta=F("2.510363")
    eps=(3*beta)**J/math.factorial(J)
    # Explicit finite-J relative errors, for all beta up to the larger production point
    cross=3**math.ceil(12*beta*m)*eps*(J+1)**(2*m-1)
    proj=m*3**math.ceil(12*beta)*eps**2
    assert cross<F(1,10**120) and proj<F(1,10**300)
    return dict(integer_cases=checks,binary_angle_cases=count,cartan_pairs=sum(cartan(v) for v in (4,8,12)),
        crystals=[crystal(L) for L in (4,8,12,16,20)],
        box8_J256_cross_ratio_upper=show(cross),box8_J256_omitted_fraction_upper=show(proj))

def prefix():
    count=0
    for i,j,l in product(range(1,9),repeat=3):
        f=[F(2*i,9),F(18-2*i,9)]
        g=[F(2*j,9),F(18-2*j,9)]
        t=F(l,9)
        p=[t*x+(1-t)*y for x,y in zip(f,g)]
        m,M=F(2,9),F(16,9)
        I=sum((x-y)**2/(2*v) for x,y,v in zip(f,g,p))
        assert 1-sum(x*y/(2*v) for x,y,v in zip(f,g,p))==t*(1-t)*I
        s=0
        def D(h):return sum((x-y)**2*(1-v/M)**h/2 for x,y,v in zip(f,g,p))
        lo,hi=0,D(0)/m
        for k in range(9):
            s+=D(k)/M
            lower,upper=s+D(k+1)/M,s+D(k+1)/m
            assert lo<=lower<=I<=upper<=hi
            lo,hi=lower,upper
            count+=1
    # Two opposite, nontrivial densities mix to one.
    assert (F(1,4)+F(7,4))/2==1 and (F(7,4)-1)**2>0
    return count

def moments():
    v=json.loads((HERE.parent/"spatial-tail/validation.json").read_text())
    rec=v['benchmark']
    B=[tuple(map(F,x)) for x in rec["normalized_old_moments"]]
    l,n2,n3=B[0][0],B[1][1],B[2][1]
    lo,hi=map(F,v["norm_bounds"])
    a,b,alpha=F(rec["tangent"]),F(4,5),F(15,16)
    cost=b*b/(2*a)
    D=F(next(i["paid_endpoint"] for i in v["rows"] if i["name"]=="quadratic_2"))
    R=lambda x: ((x-a)*(x-b))**2
    t0=F("0.026535215009")
    h=(R(t0)-R(0))/t0
    hp=3*t0*t0-4*(a+b)*t0+a*a+4*a*b+b*b
    assert h<0<hp and 1+2*t0<2*(a+b)
    assert hi*(R(0)+l*h)<cost*D
    t,y,w=F("0.027"),F(".999"),F("0.00001")
    p=(l-w*y)/t
    atoms=[(0,1-w-p),(t,p),(y,w)]
    assert min(z for x,z in atoms)>0
    E=lambda f:sum(z*f(x) for x,z in atoms)
    ratios=[E(lambda x:x**j) for j in range(1,4)]
    assert all(i<=z<=j for z,(i,j) in zip(ratios,B))
    assert lo*E(R)>=cost*D
    neg=lo*E(lambda x:x**4*(alpha-x))
    assert neg<0
    # One additional time difference at the same step, all support in [0,1].
    protected=lo*(alpha*(l-n2/alpha)**4-F(4,27)*(1-alpha)**3*n3)
    tune=F(63,64)
    tuned=lo*(alpha*(l-n2/alpha)**4-(1-alpha)**3*n3/(16*tune**2))
    assert l>n2/alpha and tuned>F(1,10**8) and tuned>protected>0
    assert tuned<=lo*E(lambda x:x**4*(alpha-x)*(1-x/tune)**2)
    assert protected<=lo*E(lambda x:x**4*(alpha-x)*(1-x)**2)
    simple=lo*(l-n2)**4
    assert simple>0
    return dict(moment_counterexample=[[str(x),str(z)] for x,z in atoms],
                unfiltered_negative_magnitude=show(-neg),one_difference_lower=show(protected),
                tuned_lower=show(tuned),
                adjacent_ratio_lower=str(t0),W4_minus_W5_lower=show(simple),
                atom_moments=list(map(str,ratios)))

def circle():
    count=0
    pairs=list(product((-1,1),repeat=2))
    for a in [F(1,5),F(2,3),F(9,10),F(99,100)]:
        for n in range(3,10):
            for s in range(1,(n+1)//2):
                assert 2*s<n
                Z=1+a**(2*n)
                def ker(h,x):return 1+a**h*x[0]*x[1]
                def law(x,y):
                    return ker(n,x)*ker(n-2*s,y)*(1+a**s*x[0]*y[0])*(1+a**s*x[1]*y[1])/(16*Z)
                assert sum(law(x,y) for x in pairs for y in pairs)==1
                for coeff in ((1,0,0,0),(0,1,2,-3),(2,-2,3,1)):
                    obs=lambda x:coeff[0]+coeff[1]*x[0]+coeff[2]*x[1]+coeff[3]*x[0]*x[1]
                    for clip in (False,True):
                        est=actual=H=t=0
                        rows=[]
                        for y in pairs:
                            j,l=ker(n+2*s,y),ker(n-2*s,y)
                            q=max(j,l) if clip else j
                            d=j-l
                            phi=sum(law(x,y)*obs(x) for x in pairs)*4*Z/l
                            C=sum(law(x,y)*obs(x)**2 for x in pairs)*4*Z/l
                            A=phi**2/q
                            assert 0<=A<=C
                            actual+=sum(law(x,y)*(obs(x)-phi/q)**2 for x in pairs)
                            H+=C*l/(4*Z)
                            t+=phi**2/(4*Z)
                            est+=d*A/(4*Z)
                            rows.append((d,q,C))
                        assert actual==H-t+est
                        for lam in (F(-1,2),F(0),F(1,3),F(1)):
                            assert actual<=H-(1-lam)*t+sum(max(0,d-lam*q)*C for d,q,C in rows)/(4*Z)
                            count+=1
    return count

def report():
    return dict(extra_bond=path(),orders=orders(),prefix_cases=prefix(),same_source=moments(),circle_bounds=circle())
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Assertions required")
    print(json.dumps(report(),sort_keys=True,indent=2))
