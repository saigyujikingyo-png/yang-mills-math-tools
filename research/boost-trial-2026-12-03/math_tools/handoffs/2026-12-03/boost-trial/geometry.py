"""Local plaquette geometry and an exact disintegration control with unequal endpoint weights."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json


def geo(shape):
    def move(p,j,n=1):
        return tuple((x+(n if i==j else 0))%shape[i] for i,x in enumerate(p))

    def face(p,i,j):
        return {(p,i),(p,j),(move(p,i),j),(move(p,j),i)}

    base=(1,0,0)
    mirror=(shape[0]-1,0,0)
    e=(base,1)
    vp=face(base,1,2)
    vn=face(mirror,1,2)
    D=(vp|vn)-{e}
    W=face(base,0,1)|face(move(base,0,-1),0,1)
    opposite=face(move(base,2,-1),1,2)
    assert len(W)==len(D)==7 and not W&D and opposite&(W|D)=={e}
    faces=[face(p,i,j) for p in product(*(range(k) for k in shape))
           for i,j in ((0,1),(0,2),(1,2))]
    assert len([q for q in faces if q<=W])==2
    assert len([q for q in faces if e in q])==4
    assert all(len(q&W)<=3 or q<=W for q in faces)
    assert not any(len(q&{(base,1),(mirror,1)})>1 or len(q&{(base,2),(mirror,2)})>1
                   for q in faces)
    return len(faces)


def deweight():
    # x for S, u for B, y,z their future partners. Both external and
    # future interactions are non-constant, including the x-u interaction.
    vals=(-1,1)
    count=0
    for i,j in product(range(1,6),range(1,5)):
        K=lambda x,y: Q(7+i*x*y)
        L=lambda u,z: Q(6+j*u*z)
        mass=lambda y,z: Q(13+3*y-2*z+i*y*z)
        # Solve conditional cancellation in y with x as the two output rows.
        entry={}
        for z in vals:
            a,b=7+i,7-i
            p=mass(1,z)
            q=mass(-1,z)
            r=-(a*p+b*q)
            s=b*p+a*q
            entry[1,z]=(a*r-b*s)/((a*a-b*b)*p)
            entry[-1,z]=(a*s-b*r)/((a*a-b*b)*q)
        for x,u in product(vals,repeat=2):
            inside=lambda y,z: (x+entry[y,z])*mass(y,z)*K(x,y)
            V=10+x+u+3*x*u
            assert sum(V*L(u,z)*inside(y,z) for y,z in product(vals,repeat=2))==0
            # Conditioning additionally on z after restoring the u-only factors.
            for z in vals:
                assert sum((9+u)*L(u,z)*inside(y,z) for y in vals)==0
                count+=1
    return count


if __name__=='__main__':
    cases=list(product((4,6,8,10),repeat=3))
    print(json.dumps(dict(boxes=len(cases),spatial_faces=sum(map(geo,cases)),restored=deweight()),indent=2))
