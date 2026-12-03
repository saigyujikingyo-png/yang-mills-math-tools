"""Build and verify the real 408-point contrast against the original free field.
Everything below is integer or rational arithmetic. Primary deliverable is a generator.
"""
from fractions import Fraction as Q
from math import gcd,lcm
from pathlib import Path
from hashlib import sha256
import sys,json
if not __debug__:raise ValueError('enable assertions')
base=Path(__file__).resolve().parent
def coefficients(k,a,q,step=4096):
    # Monic Laguerre with argument step*(1-X), and its residue in Z^2=q.
    p,r=[1],[0]
    u,v,u0,v0=Q(1),Q(0),Q(0),Q(0)
    def advance(n,p,r,u,v,u0,v0):
        m=n*(n+a); b=2*n+a+1
        new=[(step-b)*x-m*y-step*z for x,y,z in zip(p+[0],r+[0,0],[0]+p)]
        un=q*v-b*u-m*u0
        vn=u-b*v-m*v0
        return new,p,un,vn,u,v
    for n in range(k):
        p,r,u,v,u0,v0=advance(n,p,r,u,v,u0,v0)
    s,_,u2,v2,_,_=advance(k,p,r,u,v,u0,v0)
    det=u0*v-v0*u
    c1=(v0*u2-u0*v2)/det
    c2=(u*v2-v*u2)/det
    assert det>0 and c2<0
    assert u2+c1*u+c2*u0==v2+c1*v+c2*v0==0
    # Multiply out and divide exactly by step^2(1-X)^2-q.
    num=[Q(x)+c1*y+c2*z for x,y,z in zip(s,p+[0],r+[0,0])]
    g=step**2
    ans=[Q(0)]*k
    for j in range(k-1,-1,-1):
        ans[j]=num[j+2]/g
        num[j+2]-=g*ans[j]
        num[j+1]+=2*g*ans[j]
        num[j]-=(g-q)*ans[j]
    assert not any(num)
    d=lcm(*(x.denominator for x in ans))
    a=[int(x*d) for x in ans]
    scale=gcd(*a)
    a=[x//scale for x in a]
    if a[0]<0:a=[-x for x in a]
    return a
def exact(row,l):
    # Polynomial square by one integer multiplication of two packed polynomials.
    # Signs alternate in this witness. The base exceeds the total absolute weight.
    assert all(x*(-1)**j>0 for j,x in enumerate(row))
    cost=sum(map(abs,row))**2
    width=(cost.bit_length()+7)//8
    fields=2*len(row)-1
    packed=int.from_bytes(b''.join(abs(x).to_bytes(width,'little') for x in row),'little')
    square=(packed*packed).to_bytes(width*fields,'little')
    c=[(-1)**i*int.from_bytes(square[i*width:(i+1)*width],'little') for i in range(fields)]
    assert sum(c)==sum(row)**2 and sum(map(abs,c))==cost
    n=32768
    t=[n+7*i for i in range(fields)]
    # C(t,R) / C(1,0) = (t^2+R^2)^(-l-1). All arguments in units of T.
    d0=[i**(2*l+2) for i in t]
    dm=[(i-n//8)**(2*l+2) for i in t]
    dp=[(i+n//8)**(2*l+2) for i in t]
    db=[(i*i+3*n*n)**(l+1) for i in t]
    def moments(den):
        # Balanced sum for the large denominators
        vals=[Q(x,y) for x,y in zip(c,den)]
        while len(vals)>1:
            vals=[a+b for a,b in zip(vals[::2],vals[1::2])]+([vals[-1]] if len(vals)%2 else [])
        return vals[0]*n**(2*l+2)
    A,M,P,B=map(moments,(d0,dm,dp,db))
    num=64*(M+P-2*A)-Q(2,3)*(A-B)
    assert A>0 and 0<num<A/100
    det=A/100-num
    # Joint worst-case radius in units of C(T,0), same time sums combined.
    # step 7 and 4096 have no overlap across the three non-spatial offsets.
    norm=(Q(256)+Q(4,3)+Q(1,100))*cost
    scaled=det/norm
    def order(q):
        n=int((q.numerator.bit_length()-q.denominator.bit_length())*0.30103)
        while Q(10)**n>q:n-=1
        while Q(10)**(n+1)<=q:n+=1
        return n
    def leading(x):
        e=order(x)
        return [int(x*Q(10)**(11-e)),e-11]
    return dict(l=l,k=len(row),scalar_readings=4*fields,ratio_1e15_floor=int(num*10**15/A),
                min_bits=min(abs(x).bit_length() for x in row),
                max_bits=max(abs(x).bit_length() for x in row),
                ordered_signed_row_sha256=sha256(('\n'.join(map(hex,row))+'\n').encode()).hexdigest(),
                normalized_A_floor=leading(A/cost),error_radius_floor=leading(scaled))
if __name__=='__main__':
    out=[]
    for l,k in [(0,62),(1,148),(3,408)]:
        coeff=coefficients(k,2*l+1,Q(17,200)**2)
        if '--hex' in sys.argv:print('\n'.join(map(hex,coeff)))
        out.append(exact(coeff,l))
        print(out[-1],flush=True)
    path=base/'witness.json'
    if '--write' in sys.argv:path.write_text(json.dumps(out,indent=2)+'\n')
    assert out==json.loads(path.read_text())
