"""Exact finite marker, whole-prefix, and projection checks. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product


def transpose(A):
    return tuple(zip(*A))


def mul(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(u,v)) for v in transpose(B)) for u in A)


def trace(A):
    return sum(row[i] for i,row in enumerate(A))


def cyclic(c):
    S=tuple(range(c))
    plus=lambda x,y:(x+y)%c
    minus=lambda x:(-x)%c
    subs=[frozenset(range(0,c,k)) for k in range(1,c+1) if c%k==0]
    return S,plus,minus,subs


def bits():
    return tuple(range(4)),lambda x,y:x^y,lambda x:x,[
        frozenset([0]),frozenset([0,1]),frozenset([0,2]),
        frozenset([0,3]),frozenset(range(4))]


def compare(group):
    # One spatial cohomology slot. The three independent copies in (52)
    # multiply the ratios. X has two points, arbitrary labelled transitions.
    C,plus,minus,subs=group
    count=0
    negative=False
    for A,D in product(subs,repeat=2):
        I=A&D
        U=frozenset(plus(a,d) for a,d in product(A,D))
        assert len(U)*len(I)==len(A)*len(D)
        H_size=len(U)//len(A)
        def coset(a):
            return min(plus(a,d) for d in D)
        B=sorted(set(map(coset,U)))
        assert len(B)==len(A)//len(I)
        assert F(len(B),H_size)**3==F(len(A),len(D))**3
        for mag in sorted(D):
            X=(0,1)
            cells=list(product(X,B))
            k=len(cells)
            # Arbitrary nonnegative one-layer weights, reversed at negation
            def W(i,j,u):
                if i>j:
                    return W(j,i,minus(u))
                if i==j:
                    u=min(u,minus(u))
                return 1+(7*u+13*i+11*j+3*mag+4*mag*i+8*mag*j)%31
            def K(x,y):
                i,b=x
                j,r=y
                return sum(W(i,j,u) for u in U if coset(plus(b,u))==r)
            T=tuple(tuple(K(x,y) for y in cells) for x in cells)
            assert transpose(T)==T
            if any(T[i][i]*T[j][j]<T[i][j]**2 for i,j in product(range(k),repeat=2)):
                negative=True
            # full group transport, no coset compression
            Wp={(i,j,u):int(i==j and u==0)
                 for i,j,u in product(X,X,U)}
            Tp=tuple(tuple(int(x==y) for y in cells) for x in cells)
            store={}
            for n in range(1,9):
                Tp=mul(Tp,T)
                Wp={(i,j,u):sum(Wp[i,r,plus(u,minus(v))]*W(r,j,v)
                         for r,v in product(X,U)) for i,j,u in product(X,X,U)}
                store[n]=(Tp,Wp)
                hit=sum(Wp[i,i,u] for i,u in product(X,D))
                assert trace(Tp)==len(B)*hit
                # H backgrounds are averaged once at each step.
                # With total background fixed in advance there are H^(n-1) lists.
                assert F(trace(Tp),H_size**n)==F(len(A),len(D))*F(hit,H_size**(n-1))
                count+=1
            for l in (1,2,3,4):
                K_l,V=store[l]
                M=[[0]*k for i in range(k)]
                for i,j,b,u,v in product(X,X,B,U,U):
                    if plus(u,v) not in D:
                        continue
                    h=cells.index((i,b))
                    h2=cells.index((j,coset(plus(b,u))))
                    M[h][h2]+=V[i,j,u]*V[j,i,v]
                assert sum(map(sum,M))==trace(store[2*l][0])
                assert all(M[i][j]==K_l[i][j]**2 for i,j in product(range(k),repeat=2))
                count+=1
    return count,negative


def prefix():
    # Integer squares as masses, unnormalised. Each marginal is nonzero.
    trials=0
    Y=list(product(range(2),repeat=3))
    for u in range(2,15):
        A=[[1+(i*i+u*i+3*x*i+5*x*x)%17 for i in range(8)] for x in range(4)]
        P=[[v*v for v in row] for row in A]
        m=list(map(sum,P))
        for i,j in product(range(4),repeat=2):
            # Hellinger telescoping checked without floating square roots
            # by a common algebraic test separately below for each prefix.
            l=0
            for k in range(3):
                for h in product(range(2),repeat=k):
                    row=[a for a,y in enumerate(Y) if y[:k]==h]
                    x=sum(P[i][a] for a in row)
                    y=sum(P[j][a] for a in row)
                    pairs=[(sum(P[i][a] for a in row if Y[a][k]==s),
                            sum(P[j][a] for a in row if Y[a][k]==s)) for s in (0,1)]
                    (r,t),(v,w)=pairs
                    assert (x*y-r*t-v*w)**2-4*r*t*v*w==(r*w-v*t)**2
                    assert F(x*m[j]+y*m[i],2)**2>=x*y*m[i]*m[j]
                    l+=1
            assert l==7
            trials+=l
    return trials


def run():
    runs=[compare(cyclic(c)) for c in (2,3,4,6,8,9,12)]
    runs.append(compare(bits()))
    assert any(b for _,b in runs)
    print("signed one-step spectrum tested, trace and root-square identities",
          sum(i for i,_ in runs),"prefix nodes",prefix())


if __name__=="__main__":
    run()
