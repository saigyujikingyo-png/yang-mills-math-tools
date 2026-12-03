"""Moving cut checks. Finite controls and optional cold replay, no production sampling."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import cos,sin,exp,log,sqrt,pi,prod
import re,sys,json,hashlib,subprocess
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__: raise ValueError('assertions required')

def circle():
    # Symmetric positive 2x2 transfer. Keep period 10 including both end spins.
    states=list(product((-1,1),repeat=10))
    T={(-1,-1):5,(-1,1):2,(1,-1):2,(1,1):3}
    q=[prod(T[x[i-1],x[i]] for i in range(10)) for x in states]
    Z=sum(q)
    def ip(a,b):return sum(p*x*y for p,x,y in zip(q,a,b))/Z
    def project(vals,loc):
        keys=[tuple(x[i] for i in loc) for x in states]
        u,v={},{}
        for p,k,o in zip(q,keys,vals):
            u[k]=u.get(k,0)+o*p
            v[k]=v.get(k,0)+p
        return [u[k]/v[k] for k in keys]
    O=lambda x:F(x[1]-2*x[3]+x[2]*x[4],4)
    f=[O(x) for x in states]
    opp=[O([x[-i] for i in range(10)]) for x in states]
    initial=ip(f,opp)
    out=[]
    for flow in [[(0,5),(-1,5),(-1,6),(-2,6)],[(0,5),(-1,6),(-2,7)]]:
        hs=[]
        for l,r in flow:
            h=project(f,[l,r])
            hs.append(ip(h,h))
            assert project(f,list(range(r,10+l+1)) if l else [0]+list(range(r,10)))==h
            if len(hs)==1:assert hs[-1]==initial
            else:
                assert project(prev,[l,r])==h
                delta=[x-y for x,y in zip(prev,h)]
                assert ip(delta,delta)==hs[-2]-hs[-1]>0
                # Release the complete short arc, keeping just the old arc.
                mid=project(delta,list(range(l+1,r)))
                err=[x-y for x,y in zip(delta,mid)]
                assert 0<ip(err,err)<=ip(delta,delta)
            prev=h
        out.append([str(x) for x in hs])
    assert out[0][2]==out[1][1] and out[0][0]!=out[0][-1]
    # Release the two outer arms together. Check the actual joint residual
    # with singular trial costs, not just the separate diagonal terms.
    base=project(f,[0,5])
    h=[project(f,pair) for pair in [(-1,6),(-2,7)]]
    def resid(o):return [x-y for x,y in zip(o,project(o,range(6)))]
    assert not any(resid(base))
    a,b=map(resid,h)
    A,B,C=ip(a,a),ip(a,b),ip(b,b)
    assert min(A,C)>0 and B*B<A*C and B!=0
    rows=0
    for u,v in product(range(-3,4),repeat=2):
        target=[u*(x-y)+v*(y-z) for x,y,z in zip(base,*h)]
        rem=resid(target)
        assert rem==[(v-u)*x-v*y for x,y in zip(a,b)]
        cost=ip(rem,rem)
        assert cost<=((u-v)**2+v**2)*(A+C)
        # The three trials a,b,a+b have a redundant direction.
        r,s=ip(target,a),ip(target,b)
        assert (C*r*r-2*B*r*s+A*s*s)==cost*(A*C-B*B)
        assert ip(target,[x+y for x,y in zip(a,b)])==r+s
        rows+=1
    return dict(paths=len(states),norms=out,joint_rows=rows)

def spherical():
    # Haar coordinate x on S^3. Different arm priors and a nonzero magnetic field.
    # F = posterior mean of y. Conditional on y,z the density in x is e^(H x).
    rows=0
    for beta,field,c,d in product([.2,2.299188,2.510363,7.],[-.35,1.3],[.17,.72],[.24,.59]):
        vals=[]
        for n in [64,128]:
            den=var=grad=one=both=mass=ss=0.
            for i in range(1,n+1):
                x=cos(pi*i/(n+1))
                base=sin(pi*i/(n+1))**2*exp(field*x)
                plus=c*exp(beta*x)
                minus=(1-c)*exp(-beta*x)
                f=(plus-minus)/(plus+minus)
                for y,z in product((-1,1),repeat=2):
                    p=base*(c if y>0 else 1-c)*(d if z>0 else 1-d)*exp(beta*x*(y+z))
                    den+=p
                    H=field+beta*(y+z)
                    s=beta*(-3*x+(1-x*x)*H)
                    mass+=p*s*y
                    ss+=p*(s*y)**2
                    grad+=p*(1-x*x)*beta**2*(1-f*f)**2
                    var+=p*(y-f)**2
                    one+=p*.5*(y-f)**2*y*s
                    both+=p*.5*(y-f)**2*(y-z)*s
            a,b,e,w=grad/den,one/den,both/den,var/den
            assert abs(a-b)+abs(a-e)+abs(mass/den)<1e-10
            assert a<=beta*sqrt((3+24*beta)/2)*w*sqrt(log(4/w))+1e-12
            assert ss/den<=beta**2*(3+24*beta)
            vals.append(a)
        assert abs(vals[0]-vals[1])<1e-10
        rows+=1
    return dict(harmonic_rows=rows,abs_tolerance='1e-10')

def columns():
    # Exact projective ratios on positive nonstationary binary chains.
    n=0
    def mm(A,B):return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    for q in (F(1,3),F(2,3),F(41,43)):
        for seed in range(9):
            M=[[1,0],[0,1]]
            for l in range(1,15):
                a,b=1+(seed*l)%7,1+(3*seed+l)%11
                M=mm(M,[[(1+q)*a,(1-q)*b],[(1-q)*a,(1+q)*b]])
                cross=M[0][0]*M[1][1]/(M[0][1]*M[1][0])
                assert 1<=cross<=((1+q**l)/(1-q**l))**2
                n+=1
    # interpolation, using a rational geometric midpoint bound via squaring
    for i,j in product(range(1,8),repeat=2):
        u=[F(1),F(i),F(i*i)]
        v=[F(1),F(j),F(j*j)]
        assert sum(a*b for a,b in zip(u,v))**2<=sum(a*a for a in u)*sum(b*b for b in v)
    return dict(projective_rows=n)

def green():
    rows=0
    for L in range(4,33):
        for R in (1,2,4,7,13,32):
            a=R/L
            d=[4*sin(pi*k/L)**2/a**2 for k in range(L)]
            val=sum((1+x+y+z)**-2 for x,y,z in product(d,repeat=3))/L**3
            assert val<=2*a**3
            rows+=1
    # pi>3.14 by the Machin identity and alternating sums
    lower=16*(F(1,5)-F(1,3*5**3)+F(1,5*5**5)-F(1,7*5**7))-F(4,239)
    assert lower>F(157,50)
    c=F(11,3)/F(157,50)**2+F(1,16)
    assert c<F(7,16) and F(3,2)-2*c>F(5,8) and F(3,2)-c>F(17,16)
    assert F(27,64)+8*F(26,256)<2 and 1+8*F(26,256)<2
    return dict(fourier_rows=rows,slope_upper=str(c),whole_margin=str(F(3,2)-2*c-F(5,8)),
                open_margin=str(F(3,2)-c-F(17,16)))

def main():
    data=dict(circle=circle(),sphere=spherical(),columns=columns(),green=green())
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(data,indent=2)+'\n')
    assert data==json.loads((here/'report.json').read_text())
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,name=row.split()
            assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
        for path in ['return-current/check.py','corner-team/seed23-proof.py','corner-team/seed23-explore.py','corner-team/seed23-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.startswith('return') else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'Moving.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)>=10
        s+='\n'+''.join('#print axioms Moving.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Moving.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
    print(data)
if __name__=='__main__':main()
