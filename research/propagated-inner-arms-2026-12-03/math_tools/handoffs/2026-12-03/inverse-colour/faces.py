"""Exact constants and tangent projections in dimension four."""
from fractions import Fraction as Q
from itertools import product
import json
e=Q(65,24)
assert Q(10,7)**2>2
assert 32*Q(10,7)/e**2<Q(25,4)
assert 100/(12*e**2)<Q(8,7)
assert 48+32+24+32+16==152
assert 4*2*Q(1,8)*Q(2,27)/6==Q(1,81)

def unit(q):
    n=sum(x*x for x in q)
    return [Q(1-n,1+n),*[Q(2*x,1+n) for x in q]]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def proj(x,y):
    d=dot(x,y)
    return [v-d*w for v,w in zip(y,x)]
def main():
    grid=[unit(v) for v in product([-1,0,1],repeat=3)]
    count=0
    for u,v in product(grid,grid):
        # Absorb the orthogonal transformation of the second coordinate into v.
        ens=0
        for i in range(4):
            w=proj(u,proj(v,[Q(i==j) for j in range(4)]))
            ens+=dot(w,w)
        assert ens==2+dot(u,v)**2
        count+=1
    out={}
    for d in [1,2,4,16,64,256,1024]:
        sq=Q(4,(d+2)**2)*Q(d,d+2)**d
        assert sq<=4/(d*d*e*e)
        out[d]=[int(4*d*sq*Q(25,4)/b*10**10) for b in (12,24)]
    print(json.dumps(dict(projections=count,per_face_cap_in_units_1em10=out,
                          raw_cap='4/7',general_cap='8/7'),indent=2))
if __name__=='__main__':
    main()
