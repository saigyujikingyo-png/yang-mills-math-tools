#!/usr/bin/env python3
"""Finite exact certificates for CV1--CV5. No Monte Carlo or Wilson-gap claim."""
from itertools import product, combinations
from fractions import Fraction as F
import json, math

COUNT = {}
def ck(event, condition):
    if not condition: raise AssertionError(event)
    COUNT[event] = COUNT.get(event,0)+1

def plus(x,mu,N,k=1):
    y=list(x); y[mu]=(y[mu]+k)%N[mu]; return tuple(y)

def plaquettes(N):
    for x in product(*(range(n) for n in N)):
        for mu,nu in combinations(range(4),2):
            yield (x,mu,nu), frozenset([(x,mu),(plus(x,mu,N),nu),(plus(x,nu,N),mu),(x,nu)])

def cross(N,s):
    a={((s[0],s[1],j,0),2) for j in range(N[2])}
    b={((s[0],s[1],0,j),3) for j in range(N[3])}
    collar={((s[0],s[1],j,0),2) for j in (0,N[2]-1)}
    return a,b,collar

def cv1():
    out=[]
    for N in [(3,3,3,3),(4,4,4,4),(4,6,5,7),(6,4,7,5)]:
        ps=list(plaquettes(N)); a,b,col=cross(N,(0,0)); full=a|b
        pair=[p&full for _,p in ps if len(p&full)>1]
        ck('CV1',len(pair)==4)
        ck('CV1',all(len(p)==2 for p in pair))
        ck('CV1',all(len(p&a)==len(p&b)==1 for p in pair))
        vertices=set.union(*(set(p) for p in pair))
        minimum=next(k for k in range(5) if any(all(set(c)&p for p in pair) for c in combinations(vertices,k)))
        ck('CV1',minimum==2)
        bulk=full-col
        ck('CV1',len(bulk)==N[2]+N[3]-2)
        ck('CV1',all(len(p&bulk)<=1 for _,p in ps))
        for e in bulk: ck('CV1',sum(e in p for _,p in ps)==6)
        packed=0
        if N[0]%2==N[1]%2==0:
            sites=[s for s in product(range(N[0]),range(N[1])) if sum(s)%2==0]
            packed=len(sites); allbulk=set()
            for s in sites:
                aa,bb,cc=cross(N,s); allbulk |= (aa|bb)-cc
            ck('CV1',packed==N[0]*N[1]//2)
            ck('CV1',all(len(p&allbulk)<=1 for _,p in ps))
            ck('CV1',all(e[1] in (2,3) for e in allbulk))
        out.append({'geometry':N,'crossing_plaquettes':len(pair),'minimum_collar':minimum,'bulk_links_per_cross':len(bulk),'packed_crosses':packed})
    return out

def bessel_interval(n,h):
    h=F(h); term=(h/2)**n/F(math.factorial(n)); s=term; k=0
    while True:
        nxt=term*h*h/F(4*(k+1)*(k+n+1))
        ratio=h*h/F(4*(k+2)*(k+n+2))
        if ratio<1 and nxt/(1-ratio)<s/F(2**120):
            return s,s+nxt/(1-ratio)
        s+=nxt; term=nxt; k+=1

def arm_error2(x): return x*(9-2*x+x*x)/(1-x)**3

def cv2():
    out=[]
    for beta in [F(1,4),F(1),F(2),F(4),F(8),F(16)]:
        h=6*beta; I={d:bessel_interval(d,h) for d in range(1,12)}
        lo3=I[3][0]/I[1][1]; hi3=I[3][1]/I[1][0]
        q=3*beta/(3*beta+2)
        ck('CV2',hi3<q)
        for ell in range(2,6):
            ck('CV2',I[2*ell+1][1]/I[1][0]<lo3**ell)
        n=1
        while arm_error2(q**(2*n))>F(11,200)**2: n+=1
        ck('CV2',arm_error2(q**(2*n))<=F(11,200)**2)
        if n>1: ck('CV2',arm_error2(q**(2*(n-1)))>F(11,200)**2)
        out.append({'beta':str(beta),'uniform_q':str(q),'fresh_links_per_arm':n,'epsilon2_upper':str(arm_error2(q**(2*n))),'epsilon_upper_decimal':math.sqrt(float(arm_error2(q**(2*n))))})
    for x in [F(1,100),F(1,10),F(1,2)]:
        partial=sum(F((2*l+1)**2)*x**l for l in range(1,80))
        ck('CV2',partial<arm_error2(x))
    return out

def qmul(a,b):
    a0,a1,a2,a3=map(F,a); b0,b1,b2,b3=map(F,b)
    return (a0*b0-a1*b1-a2*b2-a3*b3,
            a0*b1+a1*b0-a2*b3+a3*b2,
            a0*b2+a2*b0-a3*b1+a1*b3,
            a0*b3+a3*b0-a1*b2+a2*b1)
def qinv(a): return (a[0],-a[1],-a[2],-a[3])
def comm(a,b): return qmul(qmul(qmul(a,b),qinv(a)),qinv(b))

def cv3():
    out=[]
    for N in [(3,3,3,3),(4,4,5,3)]:
        ps=list(plaquettes(N))
        sigmafaces=[(key,edges) for key,edges in ps if key[1:]==(2,3) and key[0][:2]==(0,0)]
        incid={}
        for _,edges in sigmafaces:
            for e in edges: incid[e]=incid.get(e,0)+1
        ck('CV3',all(v%2==0 for v in incid.values()))
        twistfaces={key for key,_ in ps if key[1:]==(2,3) and key[0][2:]==(0,0)}
        pairing=sum(key in twistfaces for key,_ in sigmafaces)%2
        ck('CV3',pairing==1)
        out.append({'geometry':N,'sigma_faces':len(sigmafaces),'twist_faces':len(twistfaces),'twist_pairing':pairing,'coboundary_pairing_all_link_columns':0})
    I=(1,0,0,0); a=(0,1,0,0); b=(0,0,1,0)
    ck('CV3',comm(I,I)==I)
    ck('CV3',comm(a,b)==(-1,0,0,0))
    ck('CV3',comm(tuple(-v for v in a),b)==comm(a,b))
    return out

def z4_interval(h):
    h=F(h)
    if h==0: return F(1),F(1)
    lo,hi=bessel_interval(1,h)
    return 2*lo/h,2*hi/h

def exp_interval(h):
    h=F(h); term=F(1); s=term; k=0
    while True:
        nxt=term*h/(k+1); ratio=h/(k+2)
        if ratio<1 and nxt/(1-ratio)<s/F(2**120): return s,s+nxt/(1-ratio)
        s+=nxt; term=nxt; k+=1

def cv4():
    out=[]
    for beta in [F(1),F(2),F(4),F(8),F(16)]:
        za=z4_interval(6*beta); zb=z4_interval(4*beta)
        ratio_lo=za[0]/zb[1]; ratio_hi=za[1]/zb[0]
        ck('CV4',ratio_lo>exp_interval(beta)[1])
        ck('CV4',ratio_hi<exp_interval(2*beta)[0])
        out.append({'beta':str(beta),'log_ratio_diagnostic':math.log(float((ratio_lo+ratio_hi)/2)),'certified_log_ratio_interval':[str(beta),str(2*beta)]})
    N=(4,4,5,7); a,b,c=cross(N,(0,0)); bulk=(a|b)-c
    hits={e:0 for e in bulk}
    for key,edges in plaquettes(N):
        if key[1:]==(2,3) and key[0][2:]==(0,0):
            for e in edges&bulk: hits[e]+=1
    ck('CV4',sum(hits.values())==1)
    ck('CV4',max(hits.values())==1)
    for x,y in [((5,0,0,0),(0,1,0,0)),((3,4,0,0),(0,0,1,0))]:
        p=sum((a+b)**2 for a,b in zip(x,y)); m=sum((a-b)**2 for a,b in zip(x,y))
        ck('CV4',p==m)
    return out

def cycle_survivor_counts(n):
    counts=[0]*(n+1)
    for initial in (0,1):
        dp={(initial,0):1}
        for _ in range(n):
            nd={}
            for (state,k),v in dp.items():
                for target in (0,1):
                    kk=k+(state==target==0)
                    nd[(target,kk)]=nd.get((target,kk),0)+v
            dp=nd
        for (state,k),v in dp.items():
            if state==initial: counts[k]+=v
    return counts

def cv5():
    rho=F(111,200)**2; coverage=[]
    cases=[('single_link',100,[math.comb(100,k) for k in range(101)]),('cycle_two_link',256,cycle_survivor_counts(256))]
    for name,n,counts in cases:
        ck('CV5',sum(counts)==2**n)
        P=F(sum(counts[26:]),2**n)
        gamma=1-(1-rho)*P*P
        A=83*gamma**13; bound=A/(1-A)
        ck('CV5',A<1)
        ck('CV5',bound<F(1,40000))
        coverage.append({'support':name,'links_per_arm':n,'good_arm_probability':str(P),'good_arm_probability_decimal':float(P),'matrix_word_bound_decimal':float(gamma**13),'conditional_heat_core_b_bound_decimal':float(bound),'b_bound_fraction':str(bound)})
    ck('CV5',1-(1-rho)*F(1,2**200)>F(999,1000))
    for n in [3,4,5,6]:
        direct=[0]*(n+1)
        for bits in product((0,1),repeat=n):
            k=sum(bits[i]==bits[(i+1)%n]==0 for i in range(n))
            direct[k]+=1
        ck('CV5',direct==cycle_survivor_counts(n))
    integrated=[]
    for h,upper in [(24,F(1,10)),(96,F(1,50))]:
        zh=z4_interval(h); zm=z4_interval(h-1); ex=exp_interval(1)
        plo=1-zh[1]/(ex[0]*zm[0]); phi=1-zh[0]/(ex[1]*zm[1])
        ck('CV5',0<plo<=phi<upper)
        integrated.append({'h':h,'kappa':1,'activation_diagnostic':float((plo+phi)/2),'certified_upper':str(upper)})
    rs=[F(1,3),F(2,5),F(3,7),F(4,9),F(5,11),F(6,13)]
    edges=[(0,1),(1,2),(3,4),(4,5)]
    joint={}; Z=F(0); patterns=list(product((0,1),repeat=4))
    for y in product((0,1),repeat=6):
        prior=math.prod(r if b else 1-r for r,b in zip(rs,y))
        ws=[1+int(y[i]==y[j]) for i,j in edges]
        Z+=prior*math.prod(ws)
        check_sum=F(0)
        for N in patterns:
            w=prior*math.prod((v-1 if active else 1) for v,active in zip(ws,N))
            joint[y,N]=w; check_sum+=w
        ck('CV5',check_sum==prior*math.prod(ws))
    ck('CV5',sum(joint.values())==Z)
    marginal={N:sum(joint[y,N] for y in product((0,1),repeat=6))/Z for N in patterns}
    En=F(0); Eold=F(0); Edom=F(0)
    for N in patterns:
        covered=set().union(*(set(e) for e,a in zip(edges,N) if a)) if any(N) else set()
        fresh=tuple(i for i in range(6) if i not in covered)
        groups={}
        for y in product((0,1),repeat=6):
            key=tuple(y[i] for i in sorted(covered))
            groups.setdefault(key,[]).append((y,joint[y,N]))
        for group in groups.values():
            total=sum(w for _,w in group)
            if not total: continue
            for y,w in group:
                pred=math.prod(rs[i] if y[i] else 1-rs[i] for i in fresh)
                ck('CV5',w/total==pred)
        good=any(i not in covered for i in range(3)) and any(i not in covered for i in range(3,6))
        val=F(2,5) if good else F(1)
        old=F(2,5) if not any(N) else F(1)
        En+=marginal[N]*val; Eold+=marginal[N]*old; Edom+=val/F(16)
    ck('CV5',En<=Edom)
    ck('CV5',En<Eold)
    ck('CV5',marginal[(0,0,0,0)]!=F(1,16))
    p0=sum(v for N,v in marginal.items() if N[0]); p1=sum(v for N,v in marginal.items() if N[1]); p01=sum(v for N,v in marginal.items() if N[0] and N[1])
    ck('CV5',p01!=p0*p1)
    return {'coverage':coverage,'integrated_private_source':integrated,'exact_overlapping_source':{'normalizer':str(Z),'actual_salvage_expectation':str(En),'dominating_salvage_expectation':str(Edom),'old_whole_handle_expectation':str(Eold),'activation_covariance':str(p01-p0*p1)}}

def run():
    result={'CV1':cv1(),'CV2':cv2(),'CV3':cv3(),'CV4':cv4(),'CV5':cv5(),'assertions':COUNT}
    print(json.dumps(result,indent=2,sort_keys=True))

if __name__=='__main__': run()
