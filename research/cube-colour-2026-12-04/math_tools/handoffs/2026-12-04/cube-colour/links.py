"""Direct plaquette-trace differences in a periodic, noncommuting SU(2) link field."""
from itertools import product
from random import Random


def check():
    # Twice the coordinates of the 24 Hurwitz units. Products stay in this basis.
    units = list(product((-1, 1), repeat=4))
    units += [tuple(sign*2 if k == axis else 0 for k in range(4))
              for sign in (-1,1) for axis in range(4)]
    def multiply(a,b):
        w,x,y,z=a
        v,i,j,k=b
        nums=(w*v-x*i-y*j-z*k, w*i+x*v+y*k-z*j,
              w*j-x*k+y*v+z*i, w*k+x*j-y*i+z*v)
        assert all(n%2==0 for n in nums)
        return tuple(n//2 for n in nums)
    lookup = {q:i for i,q in enumerate(units)}
    mul = [[lookup[multiply(a,b)] for b in units] for a in units]
    inv = [lookup[(w,-x,-y,-z)] for w,x,y,z in units]
    neg = [lookup[tuple(-v for v in a)] for a in units]
    rng = Random(430214)
    points = list(product(range(4),repeat=3))
    links = {(p,i):rng.randrange(24) for p in points for i in range(3)}
    def shift(p,axis):
        return tuple((n+int(i==axis))%4 for i,n in enumerate(p))
    def plaquette(p,i,j,flips):
        path=((p,i), (shift(p,i),j), (shift(p,j),i), (p,j))
        a,b,c,d=(neg[links[e]] if e in flips else links[e] for e in path)
        return units[mul[mul[mul[a][b]][inv[c]]][inv[d]]][0]
    def faces(p,flips):
        return (plaquette(p,0,2,flips),plaquette(shift(p,1),0,2,flips),
                plaquette(p,1,2,flips),plaquette(shift(p,0),1,2,flips))
    def scaled_cube(p,flips):
        u,u1,v,v1=faces(p,flips)
        return (2-u)*(2-u1)-(2-v)*(2-v1)
    empty=frozenset()
    cases=nonzero=0
    for c in points:
        x,y,z=c
        pair=[((x,(y+dy)%4,(z+dz)%4),0) for dy,dz in product(range(2),repeat=2)
              if (y+dy+z+dz)%2==0]
        e,e1=pair
        u,u1,*_=faces(c,empty)
        for p in points:
            mixed=(scaled_cube(p,pair)-scaled_cube(p,(e,))-scaled_cube(p,(e1,))+scaled_cube(p,empty))
            assert mixed == (4*u*u1 if p==c else 0)
            cases+=1
            nonzero+=int(mixed!=0)
    assert nonzero>10
    return dict(double_differences=cases, nonzero=nonzero, units=len(units))


if __name__ == "__main__":
    print(check())
