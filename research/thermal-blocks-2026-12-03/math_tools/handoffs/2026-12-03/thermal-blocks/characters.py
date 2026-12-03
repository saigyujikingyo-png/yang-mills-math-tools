"""Complex cyclic characters, independent window offsets, nonnormal words and two-sided bands."""
import math,json
import numpy as np

def run():
    rng=np.random.default_rng(357139)
    worst=0.;checks=0;bands=0;tight=0;diff=0
    def near(x,y):
        nonlocal worst
        z=float(abs(x-y)/(1+abs(y)))
        worst=max(worst,z)
        assert z<4e-12,(x,y)
    for q in range(3,10):
        ix=np.arange(2*q);lab=ix//2
        for rep in range(8):
            N=16+4*(rep%2);t=4+4*((rep//2)%2);r=1+rep%3
            h=N//2-2*r; m=t//2; b=(N-t)//2
            # Positive circulant transfer (aI+(1-a)Pi) tensor its two-state counterpart.
            lam=np.where(lab==0,1.,rng.uniform(.55,.94))*np.where(ix%2==0,1.,rng.uniform(.47,.95))
            T=lambda j:np.diag(lam**j)
            Z=lambda j:np.sum(lam**j)
            p=lam**N/Z(N);s=lam**t/Z(t)
            H=sum(np.sqrt(p*s));D=1-H*H
            phase=lambda k:np.exp(2j*math.pi*(k%q)*lab/q)
            def shift(B,k):
                v=phase(k)
                return v[:,None]*B*v.conj()[None,:]
            A=(rng.normal(size=(2*q,2*q))+1j*rng.normal(size=(2*q,2*q)))/(2*q)
            B=list(range(2+rep%min(3,q-1)))
            P=[shift(A,x) for x in range(q)]
            ast=lambda a:a.conj().T
            norm=lambda a:np.sum(np.abs(a)**2)
            R=[sum(P[x]@np.diag((lab==c)*lam**h)@ast(P[x]) for x in B)/len(B)/np.sqrt(Z(N)) for c in range(q)]
            K=sum(map(norm,R)); F=(np.trace(T(N-4*r)@np.linalg.matrix_power(ast(A)@A,2))/Z(N)).real
            nu=(lam[:,None]**(N-2*r))*abs(A.T)**2/Z(N)
            w=np.log(lam[:,None]/lam[None,:])
            arrow=(lam[:,None]*lam[None,:])**h/Z(N)
            fil=abs(sum(phase(v)[:,None]*phase(v).conj()[None,:] for v in B)/len(B))**2
            left=0.;filtered=0.;right=0j;wrong=0j
            for x in B:
                for y in B:
                    g=ast(P[y])@P[x]
                    left+=np.sum(arrow*(lab[:,None]==lab[None,:])*abs(g)**2)
                    filtered+=np.sum(arrow*fil*abs(g)**2)
                    u=x-y
                    for z in range(-len(B)+1,len(B)):
                        a=P[(u+z)%q];c=P[z%q]
                        val=np.trace(T(h)@ast(a)@c@T(h)@ast(A)@P[u%q])/Z(N)
                        near(val,np.trace(T(h)@shift(ast(g),z)@T(h)@g)/Z(N))
                        right+=(len(B)-abs(z))*val
                        checks+=1
                        if u==z:wrong+=val
            near(K,left/len(B)**2)
            near(filtered/len(B)**2,right/len(B)**4)
            assert K<=filtered/len(B)**2+1e-12
            if abs(right/len(B)**4-wrong/len(B)**2)>1e-10:diff+=1
            assert nu[w<0].sum()>0 and nu[w>0].sum()>0 and nu[w==0].sum()>0
            for limit in (1,max(1,q//2),q):
                keep=lab<limit
                xc=[sum(p[lab==j]**2/s[lab==j]) for j in range(limit)]
                chord=(nu[keep]*np.exp(-m*w[keep]/2)).sum()
                rhs=F*sum(norm(a) for a in R[:limit])*sum(map(math.sqrt,xc))**2
                assert chord**4<=rhs+1e-12
                if limit==q:near(sum(xc),Z(t)*Z(2*N-t)/Z(N)**2)
                for lo,hi in ((.003,.15),(.04,.7),(.08,1.6)):
                    mask=(w>=lo)&(w<=hi);band=nu[mask].sum()
                    d=-math.expm1(-b*lo)
                    u=np.sqrt(s/p);phi=1-H*u
                    near(sum(p*phi**2),D)
                    assert np.max(abs(phi[:,None]-np.exp(-b*w)*phi[None,:]-(1-np.exp(-b*w))))<1e-8
                    F0=np.sqrt(F*sum(p[~keep]))
                    bound=F0+math.sqrt(D)*(math.sqrt(F)+math.exp(t*hi/2)*math.sqrt(limit*K))/d
                    RK=norm(sum(R[:limit]))
                    fresh=F0+math.sqrt(D*(F+math.exp(t*hi)*RK))/d
                    assert band<=fresh+1e-12 and fresh<=bound+1e-11
                    if fresh<bound-1e-10:tight+=1
                    for alpha in (H,.75,1.25):
                        y=1-alpha*u
                        plus=sum(p[keep]*np.maximum(0,y[keep])**2)
                        minus=sum(p*np.minimum(0,y)**2)
                        r2=math.sqrt(F*(sum(p[~keep])+plus/d**2))+math.exp(t*hi/2)*math.sqrt(RK*minus)/d
                        assert band<=r2+1e-12
                    bands+=1
    return dict(inputs=56,four_positions=checks,restricted_chords=168,bands=bands,strict_improvements=tight,
                linked_offsets_change=diff,all_signed_directions=True,relative_tolerance=4e-12)
if __name__=='__main__':print(json.dumps(run(),indent=2))
