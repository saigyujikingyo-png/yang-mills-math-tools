"""Selected finite cubic periods by exact rational enclosures of radicals."""
from itertools import product
from tables import I,F,coefficients,show


def symbols(a,b,c):
    # p=(0,0,0) handled once, outside this sum.
    u,v=a+b,a*b
    r=u+c
    T=r+2
    H=r*(r+4)
    g=1/H.sqrt()
    gp=-T*g/H
    gpp=(2*T*T+4)*g/H**2
    gppp=-6*T*(T*T+6)*g/H**3
    C,B=1-a/2,1-b/2
    s,t=a*(1-a/4),b*(1-b/4)
    theta=-C*g-2*s*gp
    axial=(16*s*s*gppp+48*s*C*gpp+(12*C*C-16*s)*gp-2*C*g)/24
    pair=C*B*gp+2*(s*B+t*C)*gpp+4*s*t*gppp
    force=((3*u*r-8*u-32*r+96)*g/(6*r)
           + ((r+4)*(a*a+b*b)-8*T*u+24*r)*gp/r
           - 2*(u-4)*(v-2*u)*gpp - 8*v*(a-4)*(b-4)*gppp/3)
    kinetic=(-5*r*g*(1-a/r)/6
             + 8*T*g*((1-a/r)*(F(1,12)+(1-a/4)/r)/2-4*s/H**2))
    return theta,axial,pair,force+2*kinetic


def lattice(L):
    a,b=I(2),I(2).sqrt()
    axis={
        4:[I(0),a,I(4)],
        6:[I(0),I(1),I(3),I(4)],
        8:[I(0),a-b,a,a+b,I(4)],
    }[L]
    weights=[1]+[2]*(len(axis)-2)+[1]
    assert sum(weights)==L
    out=[I(0)]*4
    for i,j,k in product(range(len(axis)),repeat=3):
        if i+j+k:
            terms=symbols(axis[i],axis[j],axis[k])
            wt=weights[i]*weights[j]*weights[k]
            out=[a+wt*b for a,b in zip(out,terms)]
    d,A,B,g=out
    # f_K(0)=1/2 is included in the unit term, also on the deleted point.
    return d/L,A/L**3,B/L**3,(1+g/L**3)/12


if __name__=="__main__":
    for L in (4,6,8):
        h=lattice(L)
        print("L",L,"d,A,B,G",*(x.display(12) for x in h))
        show(coefficients(h,L),"d2 d3 d4 r3",8)
