"""High-order subsets and thermal endpoint identities for the array estimates."""
from itertools import combinations, product
from math import exp, log
import numpy as np


def H(d):
    d = d[d>0]
    return -np.sum(d*np.log(d))


def mi(d):
    return H(d.sum(1))+H(d.sum(0))-H(d)


def KL(d,p):
    sel = d>0
    return np.sum(d[sel]*np.log(d[sel]/p[sel]))


def forest(rng):
    # Include ties and zero edges, then exhaust every subset on each input.
    tests = 0
    cycles = 0
    for n in range(2,12):
        for it in range(15):
            b = rng.integers(0,3,(n,n))
            b = np.tril(b,-1)
            b = b+b.T
            b = b/(8*max(1,np.max(b.sum(1))))
            v = rng.uniform(0,.5,n)
            total = 1.
            for s in range(2,n+1):
                for S in combinations(range(n),s):
                    tests += 1
                    sub = b[np.ix_(S,S)]
                    bound = sub.max(axis=1)
                    if not np.all(bound>0):
                        continue
                    weight = np.prod(bound*v[list(S)])
                    total += weight
                    to = {i:max(S,key=lambda j:(b[i,j],min(i,j),max(i,j)))
                            for i in S}
                    for j in S:
                        p=j
                        for _ in S:
                            p=to[p]
                        assert to[p]!=p and to[to[p]]==p
                    cycles += sum(i<to[i] and to[to[i]]==i for i in S)
            assert total <= exp(np.sum(v*v)/32)+1e-13
    return tests,cycles


def bands(rng):
    count=0
    for d in (2,3,4,5,6):
        for _ in range(60):
            A = rng.lognormal(size=(d,d+2))
            K = A @ A.T + np.eye(d)*rng.lognormal()
            K /= np.linalg.eigvalsh(K)[-1]
            a,c = rng.integers(0,4,2)
            # A and B may collapse to slices.
            b,l = rng.integers(1,6,2)
            total=int(a+b+c+l)
            T = [np.linalg.matrix_power(K,j) for j in range(2*total+1)]
            S = np.log(np.array([np.trace(t) for t in T]))
            joint=np.einsum("ij,jk,kl,li->ijkl",T[a],T[b],T[c],T[l])/np.trace(T[total])
            marg=np.diag(T[total])/np.trace(T[total])
            info=mi(joint.reshape(d*d,d*d))
            pb=joint.sum((0,3))
            source=np.sqrt(np.outer(marg,marg))
            h_b = np.sum(pb*np.log(T[b]/source))
            h_l = np.sum(joint.sum((1,2))*np.log(T[l]/source))
            D_b=KL(pb,T[b]**2/np.trace(T[2*b]))
            assert abs(2*h_b-mi(pb)-S[2*b]+D_b)<2e-12
            assert abs(mi(pb)-mi((T[b]*T[total-b])/np.trace(T[total])))<2e-12
            assert h_l<=S[l]+2e-12
            assert info<=h_b+h_l-S[total]+2e-12
            assert info<=S[2*b]+2*(S[l]-S[total])+2e-12
            assert info<=S[2*l]+2*(S[b]-S[total])+2e-12
            count+=1
    return count


def shift(rng):
    # Genuine finite positive chains with non-reflection-symmetric words.
    tests = 0
    for d in (2,3,4,5):
        for b,w,h in product((1,2,3),(1,3),(1,2)):
            for _ in range(10):
                A=rng.uniform(.02,.4,(d,d))
                K=A@A.T+np.eye(d)*rng.uniform(.3,3.)
                K/=np.linalg.eigvalsh(K)[-1]
                t=2*b
                l=b+w+4*h+1
                R=2*l
                T=[np.linalg.matrix_power(K,j) for j in range(R+1)]
                z=np.trace(T[R])
                C=T[w]*rng.uniform(-1.,1.,(d,d))
                signed=sum(f*T[b+i*h]@C@T[l-b-i*h-w] for i,f in enumerate([1,-4,6,-4,1]))/16
                principal=np.sum(signed*signed)/z
                # Real endpoint conditional means under K_l(x,y)^2 / Z.
                assert abs(np.sum((signed/T[l])**2*T[l]**2)/z-principal)<1e-13
                rr,V=np.linalg.eigh(K)
                E=-np.log(rr)
                diff=E[:,None]-E[None,:]
                mu=np.square(V.T@C@V)*np.exp(-(R-2*w)*E[None,:])/z
                spectral=np.sum(np.exp(-t*diff)*(np.expm1(-h*diff)/2)**8*mu)
                assert abs(principal-spectral)<1e-12
                tests+=1
    return tests


def chain(rng):
    # Finite signs with all joint moments satisfying (23).
    tests=0
    for n in range(2,9):
        states=np.array(list(product((-1,1),repeat=n)))
        for k in range(9):
            signs=np.where(rng.random((n,n))<.5,-1.,1.)
            b = np.abs(signs)/(8*(n-1))
            p = np.ones(len(states))
            for j in range(2,n+1):
                for S in combinations(range(n),j):
                    coeff=rng.uniform(-1,1)*b[0,1]**j
                    p+=coeff*states[:,S].prod(axis=1)
            p/=len(states)
            assert np.min(p)>0
            Y=rng.lognormal(0.,1.,(len(states),n+1))
            Y/=Y.sum(axis=1,keepdims=True)
            joint=p[:,None]*Y
            info=mi(joint)
            m=joint.T@states/joint.sum(axis=0)[:,None]
            assert np.sum(np.square(m)*joint.sum(axis=0)[:,None])<=8*info
            for r in (1e-3,.1,1.,3.):
                t=r*rng.normal(size=n)
                assert log(p@np.exp(states@t))<=2*t@t+1e-14
                tests+=1
    return tests


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    rng = np.random.default_rng(2026121391)
    print("forest subsets and two-cycles",*forest(rng))
    print("conditional band laws",bands(rng))
    print("oriented time differences",shift(rng))
    print("joint signs",chain(rng))


if __name__=="__main__":
    main()
