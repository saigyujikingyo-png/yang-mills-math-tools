"""Small positive transfer kernels. Tests AP, not its Wilson hypotheses."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from collections import Counter

def main():
    tests=Counter()
    def bound(a,b,t):
        if not np.all(np.asarray(a)<=np.asarray(b)+3.e-11):
            raise AssertionError((t,a,b))
        tests[t]+=1
    def eq(a,b,t):
        bound(np.max(np.abs(np.asarray(a)-np.asarray(b))),0,t)
    rng=np.random.default_rng(74539313)
    # Two independent sectors are permuted, the compressed block at
    # zero momentum can have a large orthogonal complement.
    for h in (6,10,16,24,40,64):
        P=np.ones((h,h))/h
        I=np.eye(h)
        for origin in range(4):
            v=rng.random(h)+0.1
            v/=np.linalg.norm(v)
            u=np.outer(v,v)
            C=np.sqrt(2./h)
            b=np.arange(h)
            R=np.eye(h)[np.roll(b,h//2)]
            g1=(b<h//2)*C
            g2=R@g1
            zero=(I+R)/2
            diag=np.diag
            e=0.7+origin/10
            def K(t):
                return u+np.exp(-e*t)*(I-u)
            a=np.log(h)/(2*e)
            for l in (0.15,1,2,4):
                m=K(a)
                B=m*(1-I)
                u0=B*m
                u1=m*K(a+l)
                hsd=np.linalg.norm(B-K(a+l))
                bound(abs(u0-u1).sum(),np.linalg.norm(m)*hsd,'AP1 pre')
                bound(0.5*abs(u0/u0.sum()-u1/u1.sum()).sum(),np.linalg.norm(m)*hsd/u1.sum(),'AP1 TV')
                bound(hsd,np.linalg.norm(B-u)+np.exp(-e*l),'AP3')
                # Expand the retained bridge at one, two unequal intermediate gaps.
                for i,j in ((.12,.58),(.23,.77),(.6,.91)):
                    aug=(K(i*a)@K((j-i)*a)@K((1-j)*a))
                    eq(abs(aug*(B/u0.sum()-K(a+l)/u1.sum())).sum(),
                       abs(u0/u0.sum()-u1/u1.sum()).sum(),'AP1 retain')
            # A symmetric spatial half shift commutes with the Hamiltonian.
            W=rng.random((h,h)); W=W+W.T; W=.5*(W+R@W@R.T)
            W=diag(W.sum(1))-W
            vals,Q=np.linalg.eigh(W/h)
            J=(Q*np.exp(-vals))@Q.T
            A=J@J
            # More than one low sector, not necessarily an energy cutoff here.
            P0=np.outer(g1,g1)+np.outer(g2,g2)
            D=zero@(I-P0)@A@(I-P0)@zero
            eq(R@D,D,'AP12 zero')
            # U,V both retain two entire endpoints of the marked segment.
            # Collapse positive disintegrations only after weighting.
            table=rng.random((h,h,5)); table=table/table.sum(2)[:,:,None]*J[:,:,None]
            table2=rng.random((h,h,4)); table2=table2/table2.sum(2)[:,:,None]*J[:,:,None]
            for ll in (g1,g2):
                for rr in (g1,g2):
                    def report(A0,x):
                        return np.einsum('a,abc,bd,def,e->cf',x,A0,D,table2,rr,optimize=True)
                    original=report(table,ll)
                    moved=report(table[np.ix_(np.roll(b,h//2),np.roll(b,h//2),np.arange(5))],R@ll)
                    eq(original,moved,'AP12 marked')
                    bound(abs(moved).sum(),np.linalg.svd(D,compute_uv=False).sum(),'AP9')
                    # Arbitrary non-surjective coarse readout, signed joint test.
                    F=rng.uniform(-1,1,(5,4))
                    eq((original*F).sum(),(moved*F).sum(),'AP12 test')
                    for x in (.1,.4,.75):
                        D1=(I-zero)@(Q*(np.exp(-vals)*(vals>x)))@Q.T
                        bound(abs(np.linalg.eigvalsh(D1)).sum(),
                              np.exp(-x/2)*np.trace((I-zero)@(Q*np.exp(-vals/2))@Q.T),'AP11 tail')
            # Random translation on a hidden momentum doublet must translate
            # the outside vector as well. The all-pairs orbit test is not free.
            V=diag(g1)@P@diag(g1)
            bound(.4,abs(V-diag(g2)@P@diag(g1)).sum(),'AP12 outside-column trap')
    # Equality of pair laws is insufficient for a joint assertion.
    s=np.arange(128)
    for i in range(1,8):
        bits=[(s>>(i-1))%2,(s>>(i%7))%2]
        bits.append(bits[0]^bits[1])
        for a,b in ((0,1),(1,2),(0,2)):
            eq(np.bincount(bits[a]+2*bits[b])/128,.25,'AP13 pairs')
        bound(.9,abs(np.bincount(bits[0]+2*bits[1]+4*bits[2],minlength=8)/128-.125).sum(),'AP13 joint trap')
    # A uniformly positive rank-one refresh plus a screen of signs.
    # Growth of rank is allowed. AP15 compares a joint test with one output.
    for r in range(1,9):
        signed_x=np.array(list(__import__("itertools").product([-1,1],repeat=r)))
        for run in range(12):
            V=rng.normal(size=(r,2*r))
            W=rng.normal(size=(r,2*r))
            W/=np.linalg.norm(W,ord=2)*np.sqrt(2*r)
            t=rng.normal(size=2*r)
            norm=np.linalg.norm(t)
            joint=np.sum(np.abs((V*t)@W.T))
            influence=np.linalg.norm(signed_x@V,axis=1).max()
            bound(joint, np.sqrt(3.)*norm*influence, 'AP15')
            val=rng.uniform(0,1,(r,r))
            val=(val+val.T)/2
            val=val/val.sum()
            marg=val.sum(axis=0)
            independence=np.outer(marg,marg)
            c=0.7
            for delay in (.1,.8,1.5):
                p=np.exp(-delay*c)
                L=(1-p)*independence+p*val
                eq(np.sum(abs(L-independence)),p*np.sum(abs(val-independence)),'AP16')
                # an exact missing-bit secret sharing example
                z=np.repeat(np.arange(r),r); x=np.tile(np.arange(r),r)
                basis=np.zeros((r,r*r))
                basis[(z+x)%r,z*r+x]=1./(r*r)
                S=(1-p)/r**3+p*basis
                eq(S.reshape(r,r,r).sum(axis=1),np.full((r,r),1./r**2),'AP17 one share')
                eq(abs(S-1./r**3).sum(),2*p*(1-1./r),'AP17 two shares')
    print("AP",sum(tests.values()),"finite tests",dict(sorted(tests.items())))

if __name__=="__main__":
    main()
