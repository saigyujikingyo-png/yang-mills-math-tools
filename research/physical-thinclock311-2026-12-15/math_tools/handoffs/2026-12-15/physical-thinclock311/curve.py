"""Piecewise affine exponent checks for Curve.md."""
from fractions import Fraction as F

half=F(1,2)
lo=F(1,18)
mid=F(11,62)
hi=F(9,34)
a2=F(3,25)


def budgets(lam,nu,second):
    theta = (2-5*lam)/23 if second else (1-lam)/17
    delta = nu-theta
    w=delta/8
    zeta=w/20
    s=half-4*nu+3*w
    eps=-half
    e=eps+zeta
    if second:
        a=a2
        h=max((nu+2*s)/3,nu+2*s-2*lam)+w
        gap=h-(nu+min(h,lam))/2
        assert h<=s
        data={
         'B2': [a-h, a-lam, h-nu-2*lam, h-F(1,3), 4*nu-1],
         'C5': [nu+2*s-3*h,nu+2*s-2*lam-h],
         'S11': [h*3-1],
        }
    else:
        a=3*theta-(lam-lo)/4-delta/4
        h=s+w
        gap=h-(nu+lam)/2
        assert lam>=nu
        data={
         'B1': [a-s,lam-h,a-3*nu,3*a-half],
         'S12': [4*h-s-1,4*h-2*s-2],
         'S14': [s-h,h+s+e-(nu+lam)/2],
        }
    d=eps+gap+6*zeta
    k=e+gap
    if second:
        assert h<=s
        if nu+2*s-2*lam >= (nu+2*s)/3:
            assert s+d == -82*w+6*zeta
        else:
            assert s+d <= F(1,6)-17*nu/3+5*w+6*zeta
    else:
        assert h+d==-60*w+6*zeta
        assert h+s+e-(nu+lam)/2==-61*w+zeta
    q=a-nu
    b=max(F(0),a-lam)
    t=-2*a+q/2+b
    mu=max(-2*nu,eps+2*a,eps+3*nu/2,eps+q+nu)
    assert nu<a
    assert 2*t-a-eps==half-4*a-nu+2*b
    assert -s-4*nu-eps==-3*w
    data.update({
     'C,S4':[h+k, k-d, h+d, s+d, s+k, 3*h-1, h*F(3,2)-half],
     'S11,wall':[nu+3*h-1,2*d+4*h-1+(0 if second else h),3*h-1],
     'E7':[eps+a-t,eps+2*a-t,eps-t],
     'E9,E14':[-nu,-2*nu] if second else [a-3*nu,-2*nu],
     'E19':[mu,nu-F(1,7)],
     'E20':[t,eps+2*a,2*eps+4*a,eps+2*a-3*nu,q+a-s],
     'E21':[a+t,eps+3*a,2*eps+5*a,eps+a,eps+3*a-3*nu,
            mu+(0 if second else q), q+a-s, eps+q+a,eps+q+2*a],
     'E22':[-3*nu],
     'E23':[eps+3*a, -2*nu if second else a-3*nu, a-s, eps+a, -s-4*nu-eps],
     'E24':[t+a,t+eps+3*a,t-a,t+a-3*nu,q-a,q+2*b-s-4*a-eps],
     'E25':[a-5*nu,a+eps],
     'T15':[2*t-a-eps,-s-4*nu-eps,q+a-s],
    })
    for tag, values in data.items():
        target=w if tag.startswith('E') or tag=='T15' else zeta
        assert max(values) <= -target,(second,tag,lam,nu,w,values)
    return sum(map(len,data.values()))


if __name__ == '__main__':
    for second in (False,True):
        vertices=[]
        for lam in ((mid,hi) if second else (lo,mid)):
            for nu in (((2-5*lam)/23, F(1,17)) if second else
                       ((1-lam)/17,lo+(lam-lo)/48)):
                vertices.append((lam,nu))
        if not second:
            # a-lam changes sign. At the crossing, -b in eps+2*a-t is concave.
            for start, end in ((vertices[0],vertices[2]), (vertices[1],vertices[3])):
                def diff(pair):
                    l,n = pair
                    theta = (1-l)/17
                    return 3*theta-(l-lo)/4-(n-theta)/4-l
                t0=diff(start)/(diff(start)-diff(end))
                assert 0<=t0<=1
                vertices.append(tuple(u+(v-u)*t0 for u,v in zip(start,end)))
                assert diff(vertices[-1])==0
        margins=[budgets(l,n,second) for l,n in vertices]
        print('square source' if second else 'full winding',len(set(vertices)),'vertices',margins[0],'margins')
