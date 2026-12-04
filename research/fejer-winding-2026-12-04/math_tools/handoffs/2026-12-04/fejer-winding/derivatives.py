"""Independent quaternion-coordinate audit of the full and common-edge derivative budgets."""
from fractions import Fraction as F
from itertools import combinations, product

def mul(p,q):
    a,b,c,d=p
    w,x,y,z=q
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)

def conj(p):
    return (p[0],-p[1],-p[2],-p[3])

def face(q):
    return mul(mul(q[0],q[1]),mul(conj(q[2]),conj(q[3])))[0]

def test():
    axes=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    g=[tuple(F(x,5) for x in row) for row in [(1,2,2,4),(-4,1,-2,2),(2,-4,1,2),(2,2,4,1)]]
    fixtures=[axes,[axes[0]]*4,g,[conj(g[2]),g[0],axes[1],g[1]]]
    count=0
    for q in fixtures:
        assert all(sum(x*x for x in edge)==1 for edge in q)
        p=face(q)
        # A multi-index with distinct edge labels is a face with specified
        # quaternion basis insertions. Repeated-edge Hessians come from the radial term.
        block={}
        for n in range(1,5):
            for edges in combinations(range(4),n):
                entries=[]
                for coords in product(range(4),repeat=n):
                    path=list(q)
                    for e,j in zip(edges,coords):
                        path[e]=axes[j]
                    entries.append(face(path))
                block[edges]=entries
        for beta in map(F,[2,"2299188/1000000","2510363/1000000",8,32]):
            u=1/beta
            lam=1-2*u
            y=beta*(1-p)
            for allowed in ((0,1,2,3),(0,2),(1,3)):
                cost=F(0)
                for edges,values in block.items():
                    if not set(edges)<=set(allowed):
                        continue
                    if len(edges)==1:
                        values=[v-lam*q[edges[0]][j] for j,v in enumerate(values)]
                    cost+=sum(v*v for v in values)/beta**len(edges)
                cost+=F(len(allowed)*4,2)*lam**2/beta**2
                expect=(8*(1-2*u)*y+32+48*u+96*u**2 if len(allowed)==4
                        else 4*(1-2*u)*y+8-8*u+16*u**2)
                assert beta**2*cost==expect
                count+=1
    return count
