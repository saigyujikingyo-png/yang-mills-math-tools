"""SC1--2 geometry and product checks. The bound counts attempted updates."""
from collections import defaultdict
from itertools import product, combinations
from fractions import Fraction as F
from math import exp, sqrt, expm1
from seam import selected, shift, constants, check


def neighborhoods(shape,time=0):
    """One copy; second-copy keys hit the same groups. Memory O(spatial volume)."""
    check(len(shape)==4 and min(shape)>=4 and all(k%2==0 for k in shape[1:]),
          "periods")
    hits=defaultdict(set)
    for s in product(*(range(d) for d in shape[1:])):
        for i in (1,2,3):
            if not selected(*s,i):
                continue
            label=(s,i)
            for dt in (-1,0,1):
                z=((time+dt)%shape[0],)+s
                hits[z,i].add(label)
                for j in range(4):
                    if j==i:
                        continue
                    for direction in (-1,1):
                        t=z if direction>0 else shift(z,j,-1,shape)
                        hits[t,j].add(label)
                        hits[shift(t,i,1,shape),j].add(label)
                        hits[shift(z,j,direction,shape),i].add(label)
    return dict(hits)


def diagnostic(m,beta,k,total=None):
    """Floating SC1, SC2 upper estimates. total = both-copy uniform tag count."""
    check(type(k) is int and k>=0 and type(m) is int and m>0,"m,k")
    c=float(constants(beta)["per_pair"])
    p=min(1,4/m)
    if total is not None:
        check(type(total) is int and total>0,"both-copy count")
        p=min(p,114/total)
    rate=-expm1(-4*c)*m/4*exp(-(k+2*sqrt(k)+2)*p)
    return {"fixed_upper":exp(-c*max(0,m-4*k)),"iid_upper":min(1,2*exp(-rate))}


def test():
    for shape in [(4,4,4,4),(5,6,4,8),(8,6,6,6)]:
        h=neighborhoods(shape,shape[0]-1)
        groups=defaultdict(set)
        for tag,g in h.items():
            check(len(g)<=4,"per proposal")
            for label in g:
                groups[label].add(tag)
        check(4*len(groups)==3*shape[1]*shape[2]*shape[3],"number")
        check(max(map(len,groups.values()))*2<=114,"size")
        for t,(a,b) in enumerate(combinations(h,2)):
            check(len(h[a]|h[b])<=8,"two touches")
            if t>300:
                break
    # Independent no-proposal probabilities. Four groups read each bit at most four times.
    for m in (3,4,5,6,7,8):
        p=[F(i+1,m+2) for i in range(m)]
        sets=[{(i+j)%m for j in range(4)} for i in range(m)]
        a=F(2,3)
        upper4=F(1)
        for group in sets:
            leave=F(1)
            for i in group:
                leave*=p[i]
            upper4*=1-(1-a**4)*leave
        mean=F(0)
        for b in product((0,1),repeat=m):
            prob=F(1)
            for i,bit in enumerate(b):
                prob*=p[i] if bit else 1-p[i]
            mean+=prob*a**sum(all(b[i] for i in group) for group in sets)
        check(mean**4<=upper4,"read-four")
    check(diagnostic(100000,"2.299188",1000)["iid_upper"]<1,"large diagnostic")
    print("SC PASS | 3 periodic masks, proposal incidence, 6 exact read-four products")


if __name__=="__main__":
    test()
