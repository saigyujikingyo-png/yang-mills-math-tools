"""Rational witnesses and failures for short physical bridges. Python stdlib."""
from fractions import Fraction as F
from math import isqrt
import json

b=F(47,64);q=F(6,7)
w=1/(1+q)**3
d=q/(1+q)**2
eta=(1-q)/(1+q)+d*(q*q-b)/b
k=F(1,640)

def rad(x):
    n=10**22
    l=isqrt(x.numerator*n*n//x.denominator)
    a,c=F(l,n),F(l+1,n)
    assert a*a<=x<c*c
    return a,c

def bracket(m,v):
    s=m+v/m
    a,c=rad(s)
    return 1-2*m/(a+s),1-2*m/(c+s)

def exact():
    assert eta==F(4283,55601) and w==F(343,2197)
    n=0
    def h(t):return t*t*(1-t)/(1+t)
    def line(t):return t*t/13+d*(q*q-t*t)
    def diff(t):return (t-q)**2*(1-t)*(t*t+2*(1+q)*t+q)/((1+t)*(1+q)**3)
    for j in range(1025):
        t=F(j,1024)
        assert line(t)-h(t)-w*(t*t-q*q)**2==diff(t)>=0
    for i in range(33):
        for j in range(33):
            x,y=F(i,32),F(j,32)
            for l in range(17):
                z=F(l,16)
                m=z*x*x+(1-z)*y*y
                m2=z*x**4+(1-z)*y**4
                cost=z*h(x)+(1-z)*h(y)+w*(m2-2*q*q*m+q**4)
                assert cost-eta*m<=d*q*q*(1-m/b)
                if m>0:
                    raw=z*(1-x)/(1+x)+(1-z)*(1-y)/(1+y)
                    assert raw<=bracket(m,m2-m*m)[1]
                n+=1
    # Nine centers cover [47/64,1] to within 1/64. A fourth of a grid step
    # would not be a correct radius.
    centers=[F(i,64) for i in range(47,64,2)]
    assert centers[0]==b and centers[-1]+F(1,64)==1
    assert all(v-u==F(1,32) for u,v in zip(centers,centers[1:]))
    low,top=bracket(b,k)
    assert top<F(78981,10**6) and top+F(4,4096)<F(2,25)
    # A true positive reversible product. One factor is independently refreshed,
    # the other has one-microstep eigenvalue s^(1/4). The omitted sign is a rotated mixture.
    m=F(1469,2000);s=m+k/m;cap=bracket(m,k)
    assert m>b and s<1 and cap[0]>F(788,10000)>eta
    assert s-m+64*k<F(3,16)
    return {"rational_two_atom_cases":n,"tangent_grid":1025,
            "quadratic_bonus":str(w),"bridge_threshold":str(eta),
            "centers":[str(c) for c in centers],
            "raw_cap_hi_1e12":int(top*10**12)+1,
            "raw_cap_lo_1e12":int(low*10**12),
            "raw_margin_after_grid_floor_1e12":int((F(2,25)-top-F(4,4096))*10**12),
            "unshifted_false_positive":{"compressed_T":str(m),"T_peak":str(s),"K":str(k),
                "bridge_lower_floor_1e12":int(cap[0]*10**12),"wrong_threshold":str(eta)}}

def spectators():
    # Independent spins, in triplets. Updating the two colors separately costs 1/2.
    z=F(4,5)
    p=(1+z**6)/(1+z**3)**2
    v=(1-z*z)/(1+z*z)
    assert p==F(19721,35721) and v/2==F(9,82)>F(2,25)>eta
    for i in range(10):
        for j in range(10):
            if i+j==0:continue
            actual=1-((1-v)**i+(1-v)**j)/2
            assert actual>=v/2
    # Check the two-end variance by direct conditional path weights.
    def step(a,t):return (1+z*a*t)/2
    direct=F(0)
    for a in (-1,1):
        for t in (-1,1):
            aa=step(a,1)*step(1,t)/2
            bb=step(a,-1)*step(-1,t)/2
            direct+=4*aa*bb/(aa+bb)
    assert direct==v
    # Two retained shear doublets occupy two of the triplets.
    assert 4*(4+2)*p**12<1
    assert (1-F(1,20))**4>F(3,4)
    return {"one_spin_purity":str(p),"12_spins_purity_ceil_1e12":int(p**12*10**12)+1,
            "two_color_floor":str(v/2),"T_top":str(z**4),
            "bad_extra_triplet_T":str(F(19,20)**4),"product_double_count":"2 vs 1"}

def local_rows():
    assert F(4,3)*eta==F(17132,166803)
    tests=0
    for N in range(2,41):
        dist=F(sum(abs(i-j) for i in range(N) for j in range(N)),N*N)
        var=F(N*N-1,12)
        assert F(3,4)*dist**2/var==1-F(1,N*N)
        for h in range(11):
            p=F(h,10)
            # Same starting point. Conditional endpoints are independent.
            g=(1-p**2)*dist
            assert F(3,4)*g**2<var
            tests+=1
    V=F(9,41);nu=V/2
    assert F(3,4)*V**2<eta and V**2/(2*nu)==V and V/2>F(2,25)
    assert F(3,4)*2>1
    return {"finite_refresh_cases":tests,"bounded_only":str(F(3,4)*V**2),
            "second_moment":str(nu),"charged_color_average":str(V/2),
            "right_hand_coefficient":str(F(4,3)*eta)}

def report():return {"bridge":exact(),"spectators":spectators(),"finite_cells":local_rows()}
if __name__=="__main__":print(json.dumps(report(),indent=2,sort_keys=True))
