"""Exact tiny Wilson pairs, one deterministic coarse label and a two-stage likelihood ratio."""
from fractions import Fraction as Q
from spectrum import matrix_power, product, root, outward, require
from z2 import lattice, square, norm2
import json

def report(y,half):
    T,labels=lattice(2,y)
    A=matrix_power(T,half)
    B=square(A)
    C=product(A,B)
    z=norm2(A)
    u=norm2(B)
    v=norm2(C)
    Jexp=Q(z*v,u**2)
    ids=range(len(A))
    weights=[Q(B[i][i],z) for i in ids]
    require(sum(weights)==1 and all(sum(w for i,w in enumerate(weights)
            if labels[i]==k)==Q(1,4) for k in range(4)),"centre weights")
    # tilt should include the first row likelihood squared
    pstep = Q()
    weighted = Q()
    unweighted = Q()
    k2 = Q()
    err=[Q(),Q()]
    affine=[Q(),Q()]
    posterior=Q()
    full=Q()
    for i in ids:
        m=sum(A[i][j]*C[i][j] for j in ids)
        u_i=Q(m,u)
        p_i=weights[i]
        pstep+=u_i**2/p_i
        sub=Q()
        for j in ids:
            p=Q(A[i][j]**2,z)
            q=Q(A[i][j]*C[i][j],u)
            H=Q(C[i][j]**2,v)
            require(q*q==Jexp*p*H,"middle law")
            full+=q*q/p
            sub+=(q/u_i)**2/(p/p_i)
            t=Q(B[i][j]**2,B[i][i]*B[j][j])
            require(0<=t<=1,"conditional affinity")
            k2+=p*t
            label=4*weights[i]*weights[j] if labels[i]==labels[j] else Q(0)
            posterior+=2*p*label/(p+label)
            for r in range(2):
                err[r]+=p*(1-root(t,upper=not r))
                affine[r]+=root(p*label,upper=bool(r))
        require(sub>=1,"conditional chi")
        weighted+=(u_i**2/p_i)*sub
        unweighted+=p_i*sub
    require(full==weighted==Jexp and 1<=pstep<=full,"squared density telescope")
    require(err[0]<=err[1]<=1-k2<=2*err[0],"true-root swap")
    require(err[1]/5<=1-affine[1]**2,"one common label")
    require(1-affine[0]<=1-posterior<=1-affine[1]**2,"fair label check")
    return dict(y=y,n=2*half,chi_interval=err,swap_loss=1-k2,
        label_squared_loss_upper=1-affine[0]**2,label_fair_loss=1-posterior,
        expJ_minus_one=Jexp-1,first_factor=pstep,second_factor=full/pstep,
        signed_bias_if_unweighted=pstep*unweighted-full)

def run():
    return outward([report(y,half) for y in (2,3,5,15,64) for half in (1,2,4,8)])

if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
