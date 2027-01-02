"""W2--4. Verify triangular plaquette integration and rational slack. No MC."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod


def check(p):
    if not p:
        raise ArithmeticError("tree or budget mismatch")


def build(shape):
    d = len(shape)
    if d == 1:
        return ({((i,), 0) for i in range(shape[0]-1)},
                {((shape[0]-1,), 0)}, [])
    prev, height = shape[:-1], shape[-1]
    top, vertical = height-1, d-1
    base, reps, rows = build(prev)
    tree = {(x+(0,),j) for x,j in base}
    roots = {(x+(0,),j) for x,j in reps}
    faces = [(x+(0,),i,j) for x,i,j in rows]
    space = list(product(*(range(n) for n in prev)))
    tree.update((x+(t,),vertical) for x in space for t in range(top))
    roots.add(((0,)*(d-1)+(top,),vertical))
    faces.extend((x+(t,),i,vertical) for t in range(top)
                 for x in space for i in range(vertical))
    # Every tree edge points in a positive direction, increasing sum(x).
    faces.extend((x+(top,),i,vertical)
                 for x,i in sorted(base,key=lambda item:(sum(item[0]),item)))
    return tree,roots,faces


def geometry(shape):
    V,d = prod(shape),len(shape)
    tree,roots,faces = build(shape)
    def move(x,i):
        return x[:i]+((x[i]+1)%shape[i],)+x[i+1:]
    check(len(tree)==V-1 and len(roots)==d and not tree & roots)
    check(len(faces)==len(set(faces))==(d-1)*(V-1))
    sites = set(product(*(range(n) for n in shape)))
    reached = {(0,)*d}
    for x,i in sorted(tree,key=lambda t:(sum(t[0]),t)):
        check(x in reached and move(x,i) not in reached)
        reached.add(move(x,i))
    check(reached==sites)
    for i in range(d):
        x=(0,)*d
        for j in range(shape[i]):
            check((x,i) in (roots if j==shape[i]-1 else tree))
            x = move(x,i)
    known=tree|roots
    for x,i,j in faces:
        check(x in sites and 0<=i<j<d)
        links={(x,i),(x,j),(move(x,i),j),(move(x,j),i)}
        check(len(links-known)==1)
        known.update(links)
    check(known==set(product(sites,range(d))))
    check(sum(1 for _ in combinations(range(d),2))*V==6*V)
    check(3*len(faces)+6==9*V-3)
    print("W3",shape,"tree",len(tree),"loops",len(roots),"ordered faces",len(faces))


def exp_lower(q,m=60):
    val=Q(1)
    for j in range(m,0,-1):
        val=1+val*q/j
    return val


def budgets():
    # W3 lower bound: coefficient per site and residual constant at V=256.
    base=exp_lower(Q(24)-Q(75,16))/(4**9*6**3)
    check(base>1 and base**256*4**3*6**3>=2**29)
    # W3 upper bound: first value, and ratio from V to V+1.
    u=exp_lower(Q(4))
    check(u**256>=3**(3*256-3)*40*(4*256)**3)
    check(u>3**3*Q(257,256)**3)
    # W4 Rayleigh bound.
    check(exp_lower(Q(20)-Q(30,16))>=384**3)
    print("W3/4 rational exponential slack PASS")
    # log beta = 17V, fixed physical box (4,8,8,32).
    for n in (1,2,4):
        V=4*8*8*32*n**4
        lower=Q(3,2)*17*V-24*V
        check(lower==Q(3,2)*V)
        print("W1 extreme bare trajectory, n",n,"D lower",lower)


if __name__=="__main__":
    for case in ((4,4,4,4),(4,5,6,7),(4,8,8,32)):
        geometry(case)
    budgets()


def rotation():
    from math import cos, sin, sqrt
    from random import Random
    rng = Random(49)

    def quat(scale):
        v = [rng.uniform(-1,1)*scale for _ in range(3)]
        return (sqrt(1-sum(x*x for x in v)),*v)

    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))

    def act(q,t):
        a,x,y,z = q
        return (a,x,y*cos(2*t)-z*sin(2*t),z*cos(2*t)+y*sin(2*t))

    for _ in range(500):
        eps = rng.uniform(.0001,.06)
        t = rng.uniform(-1,1)
        d,x = quat(sqrt(eps)),quat(sqrt(eps))
        avg = (dot(act(x,t),d)+dot(act(x,-t),d))/2
        err = (1-cos(2*t))*dot(x[2:],d[2:])
        check(abs(dot(x,d)-avg-err)<1e-12 and err<=12*eps*t*t)
    lengths = [4,8,8,32]
    V,L = prod(lengths), max(lengths)
    M=V//lengths[1]
    for n in [1,2,3,5]:
        check((M*n**3)**4*(L*n)**10*(V*n**4)**5==M**4*L**10*V**5*n**42)
    print("WT2/3 | 500 rotation checks, polynomial exponent 42 PASS")


if __name__=="__main__":
    rotation()
