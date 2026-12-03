"""Checks for the biased trace and compact positive windows. All comparisons are rational."""
import json,random
from fractions import Fraction as Q
from itertools import product

def root_sum(z,a,b):
    # z <= sqrt(a)+sqrt(b)
    assert min(z,a,b)>=0
    r=z*z-a-b
    return r<=0 or r*r<=4*a*b
def run():
    rng=random.Random(10853)
    cnt=0;biased=0;fails=0;bands=0;ex=0
    for L in range(12,242,2):
        for k in range(1,L//3+1):
            u=Q(k,L)
            first=(2-u)/(1-u);second=(Q(1,2)-u)/(1-u)
            assert 1<=first<=3 and Q(1,4)<=second<=1
            assert (1-u)*(first-1)/2==Q(1,2)
            assert (1-u)*(1-second)*Q(4,3)==Q(2,3)
            cnt+=1
    for m in (2,3,4):
        I=range(m)
        for k in range(12):
            N=(24,32,40)[k%3];t=(2,4)[k%2];r=1+k%2
            h=N//2-2*r;b=(N-t)//2
            assert h>N//4 and 2*h+4*r==N
            lam=[Q(1)]+[Q(rng.randrange(2,20),20) for _ in I if _]
            A=[[[Q(rng.randint(-3,3)) for _ in I] for _ in I] for j in range(2)]
            Z=lambda n:sum(x**n for x in lam)
            p=[x**N/Z(N) for x in lam];q=[x**t/Z(t) for x in lam]
            nu={(i,l):lam[i]**(N-2*r)*sum(a[l][i]**2 for a in A)/(2*Z(N)) for i,l in product(I,repeat=2)}
            row=[sum(nu[i,l] for l in I) for i in I]
            def dot(a,c,i,j):return sum(a[g][i]*c[g][j] for g in I)
            F=sum(lam[i]**(N-4*r)*dot(a,a,i,j)**2 for a,i,j in product(A,I,I))/(2*Z(N))
            assert sum(w*w/z for w,z in zip(row,p))<=F
            def K(off):
                return sum(lam[i]**(h+off)*lam[j]**(h-off)*dot(a,c,i,j)**2
                           for a,c,i,j in product(A,A,I,I))/(4*Z(N))
            H=K(0)
            assert H<=K(N//4)==K(-N//4)
            biased+=1
            for i,j in product(I,I):
                if lam[i]<lam[j] and dot(A[0],A[1],i,j):fails+=1
            phi=[1-Z((N+t)//2)/Z(t)*x**(-b) for x in lam]
            D=1-Z((N+t)//2)**2/(Z(t)*Z(N))
            assert sum(w*x*x for w,x in zip(p,phi))==D
            X=Z(t)*Z(2*N-t)/Z(N)**2
            assert X==sum(a*a/bb for a,bb in zip(p,q))
            for i,l in nu:
                z=(lam[l]/lam[i])**b
                assert phi[i]-z*phi[l]==1-z
            for lo,hi in [(Q(11,10),Q(3,2)),(Q(101,100),Q(3)),(Q(9,8),Q(10))]:
                low=sum(v for (i,l),v in nu.items() if lam[i]<=hi*lam[l])
                assert low**4<=hi**t*F*X*H
                for B in (Q(1,2),Q(1),Q(4)):
                    tail=sum(x for x,y in zip(p,q) if x>B*y)
                    assert root_sum(low,F*tail,hi**t*B*H)
                    ex+=1
                mass=sum(v for (i,l),v in nu.items() if lo<=lam[i]/lam[l]<=hi)
                assert root_sum(mass*(1-lo**(-b)),D*F,D*hi**t*H)
                bands+=1
    assert fails
    return dict(sparse_allocations=cnt,biased_averages=biased,one_way_term_failures=fails,
                low_window_checks=ex,compact_positive_windows=bands,hoelder_rows=bands)
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
