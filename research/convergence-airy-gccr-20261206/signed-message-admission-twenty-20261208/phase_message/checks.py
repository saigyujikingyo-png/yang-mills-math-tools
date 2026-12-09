#!/usr/bin/env python3
"""Exact finite algebra + continuous Haar diagnostics; no Wilson Gibbs sampling."""
from pathlib import Path
from fractions import Fraction as F
import json, math, itertools, random
import numpy as np
from scipy.linalg import eigh
from scipy.special import iv, roots_jacobi, roots_legendre

ROOT=Path(__file__).resolve().parent
rng=random.Random(2026120818); nr=np.random.default_rng(2026120818)
counts={}; maxima={}; out={}
def check(name,yes):
    assert yes,name
    counts[name]=counts.get(name,0)+1
def err(name,x):maxima[name]=max(maxima.get(name,0.0),float(abs(x)))
def mat(n,m=None,zero=F(0)):
    return [[zero for _ in range(m or n)] for __ in range(n)]
def eye(n):return [[F(int(i==j)) for j in range(n)] for i in range(n)]
def tr(a):return list(map(list,zip(*a)))
def mul(a,b):return [[sum((a[i][k]*b[k][j] for k in range(len(b))),F(0)) for j in range(len(b[0]))] for i in range(len(a))]
def add(a,b):return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def sub(a,b):return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]
def scale(a,c):return [[x*c for x in row] for row in a]
def power(a,k):
    z=eye(len(a))
    for _ in range(k):z=mul(z,a)
    return z
def diag(v):return [[v[i] if i==j else F(0) for j in range(len(v))] for i in range(len(v))]
def mv(a,v):return [sum((x*y for x,y in zip(row,v)),F(0)) for row in a]
def qf(a,v):return sum((x*y for x,y in zip(v,mv(a,v))),F(0))
def fl(a):return np.array(a,dtype=float)
def det(a):
    a=[r[:] for r in a];v=F(1);n=len(a)
    for j in range(n):
        p=next((i for i in range(j,n) if a[i][j]),None)
        if p is None:return F(0)
        if p!=j:a[j],a[p]=a[p],a[j];v=-v
        pivot=a[j][j];v*=pivot
        for k in range(j,n):a[j][k]/=pivot
        for i in range(j+1,n):
            c=a[i][j]
            for k in range(j,n):a[i][k]-=c*a[j][k]
    return v
def psd_exact(a,name):
    check(name+'_symmetric',a==tr(a))
    for k in range(1,len(a)+1):
        for ix in itertools.combinations(range(len(a)),k):
            check(name+'_principal',det([[a[i][j] for j in ix] for i in ix])>=0)
def scalar_law(m,n):
    w=[[F(rng.randint(1,13)) for _ in range(n)] for __ in range(m)]
    total=sum(map(sum,w));w=scale(w,1/total)
    mu=list(map(sum,w));pi=list(map(sum,tr(w)))
    q=[[w[i][j]/mu[i] for j in range(n)] for i in range(m)]
    qa=[[w[i][j]/pi[j] for i in range(m)] for j in range(n)]
    xi=[[F(rng.randint(-7,7),8) for _ in range(n)] for __ in range(m)]
    t=[[q[i][j]*xi[i][j] for j in range(n)] for i in range(m)]
    ta=[[qa[j][i]*xi[i][j] for i in range(m)] for j in range(n)]
    return mu,pi,q,t,mul(qa,q),mul(ta,t)

# PM1 and PM2 actual nonuniform finite posterior laws.
for case in range(24):
    m,n=2+case%3,2+(case//3)%3
    mu,pi,q,t,d,b=scalar_law(m,n)
    for k in (1,2,3):
        dk,bk=power(d,k),power(b,k)
        j=[sum((bk[i][z]**2/dk[i][z] for z in range(n)),F(0)) for i in range(n)]
        v=mv(dk,j);major=sub(diag(v),power(b,2*k))
        sym=mul(diag(pi),major)
        psd_exact(sym,'posterior_power_exact')
        check('J_range_exact',all(0<=x<=1 for x in j))
        check('stationary_J_average',sum(pi[i]*v[i] for i in range(n))==sum(pi[i]*j[i] for i in range(n)))
        # Signed two-lift, its odd compression and true stationary measure.
        lift=[[d[i//2][z//2]/2+(1 if i%2==z%2 else -1)*b[i//2][z//2]/2 for z in range(2*n)] for i in range(2*n)]
        check('lift_rows_exact',all(sum(row)==1 for row in lift))
        lk=power(lift,k)
        check('lift_odd_power_exact',all(lk[2*i][2*z]-lk[2*i][2*z+1]==bk[i][z] for i in range(n) for z in range(n)))
        # Nonorthogonal two-column actual source frame.
        f=np.array([[1,i+case*.1] for i in range(n)],float)
        pw=np.array(pi,float);bf=fl(b);tf=fl(t)
        gf=f.T@np.diag(pw)@f
        hf=f.T@np.diag(pw*np.array(v,float))@f
        theta=max(eigh(hf,gf,eigvals_only=True))
        qcore=max(eigh(f.T@np.diag(pw)@bf@f,gf,eigvals_only=True))
        check('source_power_Jensen',qcore<=theta**(1/(2*k))+2e-12)
        event=np.array([i==n-1 for i in range(n)],float);jp=float(max(j[:-1]))
        eframe=f.T@np.diag(pw*(fl(dk)@event))@f
        etheta=max(eigh(eframe,gf,eigvals_only=True))
        check('transported_event_Gram',theta<=jp+(1-jp)*etheta+2e-12)
        rootpi=np.sqrt(pw);rootmu=np.sqrt(np.array(mu,float))
        sw=rootmu[:,None]*tf/rootpi[None,:]
        ortho=np.linalg.qr(rootpi[:,None]*f)[0];proj=ortho@ortho.T
        eps=np.linalg.norm(sw@(np.eye(n)-proj),2)
        check('one_sided_completion',np.linalg.norm(sw,2)**2<=theta**(1/(2*k))+eps**2+2e-12)

# Rare positive channel: an averaged J cannot pay a rare normalized source.
epsilon,delta=F(1,64),F(1,512);pi=[1-epsilon,epsilon]
q=[[F(int(i==j))*(1-delta)+delta*pi[j] for j in range(2)] for i in range(2)]
d=mul(q,q);b=scale([[F(0),F(0)],[F(0),d[1][1]]],(1-delta)**2)
for k in (1,2,4):
    bk,dk=power(b,k),power(d,k)
    j=[sum(bk[i][z]**2/dk[i][z] for z in range(2)) for i in range(2)]
    check('rare_mean_exact',sum(pi[i]*j[i] for i in range(2))<=epsilon)
check('rare_norm_near_one',b[1][1]>F(99,100))
out['rare_control']={'mean_J_at_most':float(epsilon),'B_norm':float(b[1][1])}

# Full-spin analytic rotor bound evaluation, not a Gibbs experiment.
rotors=[]
for beta in (1.,8.,32.,128.):
    for w in sorted(set([1,max(1,int(beta/4)),int(beta)])):
        for m in (1,16,1024,1048576):
            q=beta/(beta+1.5);k=max(1,math.ceil(math.log(16*m)/(w*math.log(1/q))))
            z=q**(2*w*k);e=(1+z)/(1-z)**3-1
            check('rotor_tail_conditions',z<1/8 and e<=8*z+1e-14)
            bound=(16*m)**(1/k)*q**(2*w)
            check('rotor_uniform_bound',bound<=q**w+2e-14)
            exact=(iv(2,beta)/iv(1,beta))**(2*w)
            check('rotor_bound_vs_exact',exact<=bound+2e-14)
            rotors.append({'beta':beta,'w':w,'M':m,'k':k,'exact_B':exact,'posterior_bound':bound,'uniform_bound':q**w})
out['rotor_cases']=rotors

# PM3: continuous Haar moments and erased intermediate odd coordinate.
t,wt=roots_jacobi(200,.5,.5);a,wa=roots_legendre(80)
haar=[]
for beta in (.1,.5,1.,2.,8.,32.,64.,128.):
    mass=wt*np.exp(beta*(t-1));mass/=sum(mass)
    a2=iv(2,beta)/iv(1,beta)
    err('haar_first_moment',sum(mass*t)-a2)
    check('haar_first_moment_diagnostic',abs(sum(mass*t)-a2)<2e-12)
    for degree in (1,3,5):
        for c in (-.9,-.6,-.2,0.,.3,.8):
            x1=math.sqrt(1-c*c)*a;response=np.zeros_like(x1)
            for j in range(degree//2+1):
                coefficient=math.comb(degree,2*j)/(2*j+1)
                radial=sum(mass*t**(degree-2*j)*(1-t*t)**j)
                response+=coefficient*radial*x1**(degree-2*j)*(1-x1*x1)**j
            coarse=float(np.dot(wa,response)/2)
            err('coarse_odd_erasure',coarse)
            check('coarse_odd_erasure_diagnostic',abs(coarse)<2e-14)
    haar.append({'beta':beta,'true_return_for_2x0':a2*a2,'compressed_odd_step':0.0})
out['continuous_haar_control']=haar
# Discrete memory recursion, exact arithmetic with no Markov surrogate claim.
for case in range(18):
    n=4;tt=[[F(rng.randint(-2,2),12) for _ in range(n)] for __ in range(n)]
    p=diag([F(1),F(1),F(0),F(0)]);q0=sub(eye(n),p)
    aa=mul(mul(p,tt),p);ee=mul(mul(p,tt),q0);ff=mul(mul(q0,tt),p);hh=mul(mul(q0,tt),q0)
    mm=[p,aa]
    for k in range(1,8):
        z=mul(aa,mm[k])
        for j in range(k):z=add(z,mul(mul(mul(ee,power(hh,k-1-j)),ff),mm[j]))
        check('memory_recursion_exact',z==mul(mul(p,power(tt,k+1)),p));mm.append(z)
    loss=sub(mul(mul(p,mul(tr(tt),tt)),p),mul(tr(aa),aa))
    check('hidden_square_exact',loss==mul(tr(ff),ff))

# Matrix tools and exact normalized cycles, with rational orthogonal frames.
def perm3():
    p=list(range(3));rng.shuffle(p);a=mat(3)
    for i,j in enumerate(p):a[i][j]=F(rng.choice([-1,1]))
    if det(a)<0:a[0]=[-x for x in a[0]]
    return a
def blocks_to_array(a):return np.block([[fl(x) for x in row] for row in a])
for case in range(6):
    n,r=3,3
    weights=[[F(rng.randint(1,5)) for j in range(n)] for i in range(n)]
    weights=add(weights,tr(weights));total=sum(map(sum,weights));weights=scale(weights,1/total)
    pi=list(map(sum,weights));dd=[[weights[i][j]/pi[i] for j in range(n)] for i in range(n)]
    hh=[[None]*n for _ in range(n)];uu=[[None]*n for _ in range(n)];rr=[[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(i,n):
            h=diag([F(rng.randint(1,4),4) for _ in range(r)])
            u=eye(r) if i==j else perm3()
            hh[i][j]=h;uu[i][j]=u;rr[i][j]=mul(h,u)
            hh[j][i]=mul(mul(tr(u),h),u);uu[j][i]=tr(u);rr[j][i]=tr(rr[i][j])
    kval=[]
    for i in range(n):
        s=mat(r)
        for j in range(n):s=add(s,scale(hh[i][j],dd[i][j]))
        kval.append(sub(eye(r),s))
    for half in (2,3):
        length=2*half;dk=power(dd,half);amat=[];edge=[mat(n) for _ in range(length)]
        for root in range(n):
            acc=mat(r);mass=F(0)
            for middle in itertools.product(range(n),repeat=length-1):
                path=(root,)+middle+(root,);opposite=path[half]
                prob=pi[opposite]/(pi[root]*dk[root][opposite]);amp=F(1);hol=eye(r)
                for i in range(length):
                    x,y=path[i:i+2];prob*=dd[x][y];amp*=min(hh[x][y][z][z] for z in range(r));hol=mul(hol,uu[x][y])
                mass+=prob
                for i in range(length):edge[i][path[i]][path[i+1]]+=pi[root]*prob
                defect=sub(eye(r),hol);acc=add(acc,scale(mul(tr(defect),defect),prob*amp))
            check('matrix_cycle_mass_exact',mass==1);amat.append(acc)
        check('matrix_cycle_edge_marginals_exact',all(x==weights for x in edge))
        # Analytic Loewner theorem: exact rational field checks + floating spectrum diagnostic.
        for trial in range(12):
            f=[[F(rng.randint(-4,4)) for _ in range(r)] for __ in range(n)]
            energy=F(0);bound=F(0)
            for i in range(n):
                energy+=pi[i]*sum(x*x for x in f[i]);bound+=pi[i]*qf(add(kval[i],scale(amat[i],F(1,2*length*length))),f[i])
                for j in range(n):energy-=pi[i]*dd[i][j]*sum(x*y for x,y in zip(f[i],mv(rr[i][j],f[j])))
            check('matrix_cycle_energy_exact',energy>=bound)
        bb=blocks_to_array([[scale(rr[i][j],dd[i][j]) for j in range(n)] for i in range(n)])
        sw=np.repeat(np.sqrt(np.array(pi,float)),r);bw=sw[:,None]*bb/sw[None,:]
        loss=np.zeros_like(bw)
        for i in range(n):loss[r*i:r*(i+1),r*i:r*(i+1)]=fl(add(kval[i],scale(amat[i],F(1,2*length*length))))
        low=min(np.linalg.eigvalsh(np.eye(n*r)-bw-loss))
        check('matrix_cycle_Loewner_diagnostic',low>=-2e-12)
        # Exact gauge covariance, per field and every root; recompute one cycle holonomy.
        oo=[perm3() for _ in range(n)]
        path=(0,1,2,1,0);hol=eye(r);holp=eye(r)
        for i in range(4):
            x,y=path[i:i+2];hol=mul(hol,uu[x][y]);holp=mul(holp,mul(mul(oo[x],uu[x][y]),tr(oo[y])))
        check('matrix_holonomy_gauge_exact',holp==mul(mul(oo[0],hol),tr(oo[0])))

# PM5 rational rank-deficient control and CP propagation.
i3=eye(3);proj=diag([F(1),F(0),F(0)]);e=mat(3);e[0][1]=1
rdiag=diag([F(1),F(2,3),F(2,3)]);rr=[[rdiag,e],[tr(e),rdiag]];dd=[[F(3,4),F(1,4)],[F(1,4),F(3,4)]]
def cp_exact(x):
    result=[]
    for i in range(2):
        a=mat(3)
        for j in range(2):a=add(a,scale(mul(mul(rr[i][j],x[j]),tr(rr[i][j])),dd[i][j]))
        result.append(a)
    return result
x1=cp_exact([i3,i3]);x2=cp_exact(x1)
check('CP_control_step1_exact',x1==[diag([F(1),F(1,3),F(1,3)]),diag([F(3,4),F(7,12),F(1,3)])])
check('CP_control_step2_exact',x2==[diag([F(43,48),F(1,9),F(1,9)]),diag([F(9,16),F(4,9),F(1,9)])])
bb=blocks_to_array([[scale(rr[i][j],dd[i][j]) for j in range(2)] for i in range(2)])
check('CP_control_positive',min(np.linalg.eigvalsh(bb))>=0)
exact=(5+math.sqrt(5))/8;err('CP_control_eigenvalue',np.linalg.norm(bb,2)-exact)
check('CP_control_bound',exact< (43/48)**.25 <1)
out['rank_deficient_control']={'exact_norm':exact,'CP_bound':(43/48)**.25,'one_step_essential_loss':0,'polar_cycle_loss':0}

# Genuine positive common-joint matrix marked channels T, followed by B=T*T.
for case in range(32):
    m,n,r=3+case%2,2+case%3,2+case%2
    w=nr.uniform(.2,2.,(m,n));w/=sum(w.flat);mu=w.sum(1);pi=w.sum(0);q=w/mu[:,None]
    marks=[[None]*n for _ in range(m)]
    for x in range(m):
        for y in range(n):
            u,_,v=np.linalg.svd(nr.normal(size=(r,r)));marks[x][y]=nr.uniform(.3,1.)*(u@v)
    tf=np.block([[q[x,y]*marks[x][y] for y in range(n)] for x in range(m)])
    sx=np.repeat(np.sqrt(mu),r);sy=np.repeat(np.sqrt(pi),r);tw=sx[:,None]*tf/sy[None,:];bw=tw.T@tw
    d=(w/pi[None,:]).T@q
    b= bw/sy[:,None]*sy[None,:]
    rb=[[b[i*r:(i+1)*r,j*r:(j+1)*r]/d[i,j] for j in range(n)] for i in range(n)]
    xx=[np.eye(r) for _ in range(n)];sumloss=[np.zeros((r,r)) for _ in range(n)]
    def cp(z):return [sum(d[i,j]*rb[i][j]@z[j]@rb[i][j].T for j in range(n)) for i in range(n)]
    vv=[np.eye(r)-z for z in cp(xx)];advance=vv
    for k in range(1,6):
        xx=cp(xx);sumloss=[sumloss[i]+advance[i] for i in range(n)];advance=cp(advance)
        err('CP_loss_sum',max(np.linalg.norm(np.eye(r)-xx[i]-sumloss[i]) for i in range(n)))
        diagx=np.zeros_like(bw)
        for i in range(n):diagx[i*r:(i+1)*r,i*r:(i+1)*r]=xx[i]
        low=min(np.linalg.eigvalsh(diagx-np.linalg.matrix_power(bw,2*k)))
        check('CP_power_Loewner_diagnostic',low>=-2e-12)
        bound=max(np.linalg.norm(z,2) for z in xx)**(1/(2*k))
        check('CP_actual_marked_joint_norm',np.linalg.norm(tw,2)**2<=bound+2e-12)

# Existing axis mechanism is an exact zero-novelty control for PM4 matrix occupation.
rx=diag([F(1),F(-1),F(-1)]);ry=diag([F(-1),F(1),F(-1)])
ax=mul(tr(sub(i3,rx)),sub(i3,rx));ay=mul(tr(sub(i3,ry)),sub(i3,ry))
check('axis_control_exact',scale(add(ax,ay),F(1,2))==diag([F(2),F(2),F(4)]))

out.update({'status':'PASS','seed':2026120818,'assertion_counts':counts,'total_assertions':sum(counts.values()),'max_abs_errors':maxima,'scope':'Exact finite algebra and floating continuous Haar/operator diagnostics. No interval proof, no interacting Wilson Gibbs, no physical source admission or mass gap.'})
text=json.dumps(out,indent=2,sort_keys=True)
(ROOT/'CHECKS.json').write_text(text+'\n')
print(text)
