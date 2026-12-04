"""Independent rational fixtures for the two walls, loop support and signed controls."""
from fractions import Fraction as Q
from itertools import product
from sympy import Matrix, diag


def circle():
    count=0;worst=False;examples=[]
    for p in (Matrix([[5,1],[1,4]]),Matrix([[6,1,1],[1,5,1],[1,1,4]])):
        k=p.rows
        m=diag(*[1,-2,3][:k])
        for nt in (12,16,20):
            half=nt//2;pp=[p**i for i in range(nt+1)]
            z=pp[nt].trace()
            def bridge(j):
                op=pp[j]*m*pp[half-j]
                return Matrix(k,k,lambda x,y:op[x,y]/pp[half][x,y])
            b=[bridge(j) for j in (1,2)]
            for c in (Q(53988,10**6),Q(47070,10**6),Q(1,3)):
                f=b[1]-c*b[0]
                norm=sum(pp[half][x,y]**2*f[x,y]**2 for x,y in product(range(k),repeat=2))/z
                am=[(m*pp[j]*m*pp[nt-j]).trace()/z for j in range(5)]
                assert norm==am[4]-2*c*am[3]+c**2*am[2]
                for g in (diag(*[-1,2,4][:k]),diag(*[2,1,3][:k])):
                    corr=sum(pp[half][x,y]**2*f[x,y]*g[x,x] for x,y in product(range(k),repeat=2))/z
                    assert corr==((g*pp[2]*m*pp[nt-2]).trace()-c*(g*pp[1]*m*pp[nt-1]).trace())/z
                    count+=1
                one=sum(sum(pp[half][x,y]**2*f[x,y] for y in range(k))**2/pp[nt][x,x] for x in range(k))/z
                assert norm>one and norm!=am[4]+c*c*am[2]
                if not worst:
                    examples=[str(norm),str(one)];worst=True
    return dict(checks=count,two_walls_and_one=examples)


def layout():
    counts=[0,0,0]
    for l in (4,6):
        def move(x,axis,n):
            y=list(x);y[axis]=(y[axis]+n)%l;return tuple(y)
        def path(x,axis,vert,height):
            ans=[]
            for d,s,n in ((axis,1,1),(vert,1,height),(axis,-1,1),(vert,-1,height)):
                for _ in range(n):
                    y=move(x,d,s);ans.append((x if s==1 else y,d));x=y
            return ans
        for cut in range(l):
            allowed={(cut+delta)%l for delta in (-1,0,1)}
            for i,j in product(range(l),repeat=2):
                for r,k in ((0,2),(1,0),(2,1)):
                    for a in (r,(r+1)%3):
                        for height in ((1,2) if r==0 else (2,)):
                            z=(cut-int(k==2 and height==2))%l
                            edges=path((i,j,z),a,k,height)
                            assert all(x[2] in allowed for x,_ in edges)
                            colors=[(x,axis) for x,axis in edges if axis==2 and x[2]==cut and (x[0]+x[1])%2==0]
                            assert len(set(colors))==len(colors)<=2
                            for x,axis in colors:
                                for y,_ in colors:
                                    if x!=y:assert all(move(x,ax,sg)!=y for ax in (0,1) for sg in (-1,1))
                            counts[len(colors)]+=1
    assert min(counts)>0
    return dict(loops_by_selected_edges=counts,total=sum(counts))


def crossed_branches():
    # Different branches factor; the two depths in one branch may be strongly correlated.
    pts=[((1,0,2,-1),2),((-2,1,4,3),3),((3,2,-2,1),1)]
    n=sum(w for _,w in pts)
    l=[Q(sum(arg[i]*w for arg,w in pts),n) for i in range(4)]
    checks=0
    for i,j in product(range(4),repeat=2):
        two=Q(sum(a[i]*b[j]*x*y for a,x in pts for b,y in pts),n*n)
        assert two==l[i]*l[j]
        checks+=1
    for c in (Q(53988,10**6),Q(47070,10**6)):
        # Independent positive binary chains with eigenvalues c,2c. Source U+V.
        d1=5*c*c;df=4*c**4;h=Q(1,25)
        assert c*c-d1*h>0 and -df*h<0
    return dict(fork_products=checks,blind_positive_transfers=2)


def affine():
    # Optimal correction may mix words or have a genuinely singular cost.
    n=0
    for t in (1,2,3):
        a=Matrix([[1,0],[0,1],[t,-1],[2,0]])
        for change in (Matrix([[0,0],[0,0],[0,0],[0,0]]),
                       Matrix([[0,0],[0,0],[t,2*t],[1,2]]),
                       Matrix([[0,0],[0,0],[t,1],[-1,2]])):
            # First two rows represent the fixed old conditional image.
            s=change.T*change;c=change.T*a
            assert s*s.pinv()*c==c
            opt=a-change*s.pinv()*c
            assert opt.T*opt==a.T*a-c.T*s.pinv()*c
            assert (opt[:2,:])==a[:2,:]
            for l in (Matrix([[0,0],[0,0]]),Matrix([[1,2],[3,4]])):
                trial=a-change*l
                diff=trial-opt
                assert trial.T*trial-opt.T*opt==diff.T*diff
                n+=1
    return dict(singular_and_full_rank_comparisons=n)


if __name__=="__main__":
    import json
    print(json.dumps(dict(circle=circle(),layout=layout(),branches=crossed_branches(),affine=affine()),indent=2))
