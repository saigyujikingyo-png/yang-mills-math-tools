"""Finite positive countermodels and exact tests against all 21 finite-circle moment coordinates."""
from fractions import Fraction as F
from math import prod, lcm
from scipy.stats import f as fisher

# The entries are integers over 10^8. Nearest rational coefficients of a retrospective search.
PARAM={
    4:[2606820,13200000,74000000,1876294,13943312,928976,18,
       102418305,780302257,-159384512,1769190,6596959],
    6:[2236971,8711626,51453015,1122290,13550657,2264158,56,
       78337055,1350675247,-167769525,1317383,6968453]}

def determinant(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-
            a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+
            a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))

def parameters(box,eps):
    p=[F(n,10**8) for n in PARAM[box]]
    x=[F(1,10**6),*p[:3]]
    w=p[3:7]
    den=[w[i]*v*(1-v*v)*prod(v-z for j,z in enumerate(x) if i!=j) for i,v in enumerate(x)]
    h=[den[0]/d for d in den]
    for j in (1,2,3):
        assert sum(t*a*(1-v*v)*v**j for t,a,v in zip(h,w,x))==0
    b=[p[7]+p[8]*v+p[9]*t+eps*v*v for v,t in zip(x,h)]
    return x,w,b,p[10],p[11]

def moment(x,j,circle):
    return (x**j+x**(288-j))/(1+x**288) if circle else x**j

def model(box,eps=F()):
    x,w,b,z,wz=parameters(box,eps)
    def table(circle):
        ans=[]
        for j in range(7):
            val=[wi*moment(xi,j,circle) for xi,wi in zip(x,w)]
            ans.append([sum(val),sum(t*y for t,y in zip(val,b)),
                        sum(t*y*y for t,y in zip(val,b))+wz*moment(z,j,circle)])
        return ans
    vac=table(False)
    D=[[vac[i+j][0] for j in (1,2,3)] for i in (1,2,3)]
    assert D[0][0]>0 and D[0][0]*D[1][1]>D[0][1]**2 and determinant(D)>0
    dm=[vac[i][0]-vac[i+2][0] for i in range(5)]
    db=[vac[i][1]-vac[i+2][1]-F(23,16)*dm[i] for i in range(5)]
    a=dm[1:4];brow=db[1:4];cross=[a[1]*brow[2]-a[2]*brow[1],
                                   a[2]*brow[0]-a[0]*brow[2],
                                   a[0]*brow[1]-a[1]*brow[0]]
    assert cross[2]!=0
    det=determinant([a,brow,dm[2:5]])
    assert (det==0)==(eps==0)
    ell=8 if box==4 else 6
    purity=prod((1+u**(2*ell))/(1+u**ell)**2 for u in [*x,z])**3
    threshold=F(583473007 if box==4 else 675653956,10**9)
    assert purity>threshold
    return [item for row in table(True) for item in row],det,purity,determinant(D)

def original_circle_table(box):
    x,w,_,_,_=parameters(box,F())
    rate,maxlag,gram=(F(".81"),13,F("1.3838e-8")) if box==4 else (F(".75"),75,F("1.1967e-8"))
    denom=[1+z**288 for z in x]
    scale=10**27
    W=[sum(wi*(z**j+z**(288-j))/d for wi,z,d in zip(w,x,denom)) for j in range(maxlag+5)]
    lower=[F((v*scale)//1,scale) for v in W]
    upper=[v+F(1,scale) for v in lower]
    assert lower[2]>gram and (lower[2]-gram)*(lower[4]-gram)>upper[3]**2
    for j in range(1,maxlag+1):
        bound=rate**j
        p=[bound*lower[k]-upper[k+j] for k in (2,3,4)]
        maxoff=max(abs(p[1]),abs(bound*upper[3]-lower[3+j]))
        assert p[0]>0 and p[2]>0 and p[0]*p[2]>maxoff**2
    return maxlag

def statistics(raw):
    """Raw MC frames are binary64 dyadic rationals; sum exactly within each of the 48 chains."""
    n=48
    means=[]
    for chain in raw.reshape(n,n,21):
        means.append([sum(map(F.from_float,column),F())/n for column in chain.T])
    avg=[sum(col)/n for col in zip(*means)]
    centered=[[v-a for v,a in zip(row,avg)] for row in means]
    cov=[[sum(row[i]*row[j] for row in centered)/(n*(n-1))
          for j in range(21)] for i in range(21)]
    scale=lcm(*(v.denominator for row in cov for v in row))
    # Fraction-free Gauss-Jordan on [scale*cov | I]. Positive leading minors avoid pivot swaps.
    dim=len(cov)
    aug=[[int(v*scale) for v in row]+[int(i==j) for j in range(dim)] for i,row in enumerate(cov)]
    prev=1
    for k in range(dim):
        pivot=aug[k][k]
        assert pivot>0
        for i in range(dim):
            if i==k:
                continue
            factor=aug[i][k]
            for j in range(2*dim):
                if j!=k:
                    aug[i][j],r=divmod(pivot*aug[i][j]-factor*aug[k][j],prev)
                    assert r==0
            aug[i][k]=0
        prev=pivot
    inv=[[F(scale*v,prev) for v in row[dim:]] for row in aug]
    for i in range(dim):
        for j in range(dim):
            assert sum(a*b for a,b in zip(cov[i],inv[j]))==int(i==j)
    return avg,cov,inv

def ellipsoid(obs,stats):
    avg,cov,inv=stats
    tol=F(1,10**19)
    delta=[F(v//tol)*tol-a for v,a in zip(obs,avg)]
    grad=[sum(x*y for x,y in zip(row,delta)) for row in inv]
    value=sum(z*g for z,g in zip(delta,grad))
    error=2*tol*sum(map(abs,grad))+tol**2*sum(abs(x) for row in inv for x in row)
    from rows import old_rows
    zscore=max((abs(z)+tol)**2/cov[i][i] for i,z in enumerate(delta))
    for temporal in (False,True):
        for raw in old_rows(temporal).reshape(6,21):
            co=[F(float(t)) for t in raw]
            val=sum(a*z for a,z in zip(co,delta))
            var=sum(a*cov[i][j]*b for i,a in enumerate(co) for j,b in enumerate(co) if a and b)
            zscore=max(zscore,(abs(val)+tol*sum(map(abs,co)))**2/var)
    return value-error,value+error,zscore

def audit(frames):
    # Common 95% working coverage for the two marginal ellipsoids, without independence.
    crit=21*47/27*fisher.ppf(.975,21,27)
    assert 81.76<crit<81.77
    for raw,box in zip(frames,(4,6)):
        stats=statistics(raw)
        print("older two-time circle inequalities",box,original_circle_table(box))
        signs=[]
        for i in (-1,0,1):
            obs,det,purity,den=model(box,F(i,10**6))
            l,u,individual=ellipsoid(obs,stats)
            assert u<(64 if box==4 else 16) and individual < F(231 if box==4 else 175,100)**2
            signs.append((det>0)-(det<0))
            print("control",box,"perturb",i,"T2",float(l),float(u),"largest single SE",float(individual)**.5,
                  "short purity",float(purity),"det D",float(den),"det response sign",signs[-1])
        assert signs[0]*signs[2]==-1 and signs[1]==0
