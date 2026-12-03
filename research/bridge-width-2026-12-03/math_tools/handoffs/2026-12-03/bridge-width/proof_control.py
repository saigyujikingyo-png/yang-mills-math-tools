from fractions import Fraction as F
from math import factorial
def zpair(s):
    # Positive sums for z and z', with an upper geometric remainder.
    a=z=F(1)
    zp=F(0)
    for j in range(1,65):
        a*=s*s/(4*j*(j+1))
        z+=a
        zp+=2*j*a/s
    r=s*s/(4*64*66)
    return z,z+a*r/(1-r),zp,zp+128*a/s*r/(1-r)
def elo(s):
    a=y=F(1)
    for j in range(1,65):
        a*=s/j
        y+=a
    return y+a*(s/65)/(1-s/65)
for l,m,b,ca,cs in [(12,6,F('2.299188'),F('1.424e-32'),F('5.634e-10')),
                    (24,12,F('2.510363'),F('1.707e-35'),F('5.270e-10'))]:
    z,Z,d,D=zpair(b)
    t=d/Z
    y,Y,h,H=zpair(6*b)
    u=H/y
    c=1-3*u/(6*b)-u*u
    M=elo(b)*(zpair(5*b)[1]/z)**4
    area=c*t**8/(8*(1+t**4)**2*M**2)
    R=((1+4/b)**4-1)/4
    k=F(m,m-2)
    single=c**3/(4*(R+k*c)**2)
    assert c>0 and area>ca and single>cs
    print(l,'t,c,M,area,single',*(float(j) for j in (t,c,M,area,single)))
    def key(a):
        x,y,z=a
        return (x+2*y+3*z)%6
    from itertools import product
    for k in (0,3):
        pts=[a for a in product(range(l),repeat=3) if key(a)==k]
        assert len(pts)==l**3//6
        faces=set()
        for x,y,z0 in pts:
            B={(0,(x+i)%l,(y+j)%l,z0) for i,j in [(0,0),(1,0),(-1,0),(0,1),(0,-1)]}
            B|={(1,x,(y+j)%l,(z0-h)%l) for j,h in product(range(2),repeat=2)}
            B|={(2,(x+j)%l,y,(z0-h)%l) for j,h in product(range(2),repeat=2)}
            assert len(B)==13 and not faces&B
            faces|=B
    assert all((i+2*j)%6!=3 for i,j in [(0,0),(1,0),(-1,0),(0,1),(0,-1)])
