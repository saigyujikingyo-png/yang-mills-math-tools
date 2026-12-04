#!/usr/bin/env python3
"""Exact controls for the conditional-response physical-price interface.

Finite algebra/positive-transfer models only; no Wilson sampling or field-theory
proof. Standard library only. Default compares the frozen JSON. --record writes.
"""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

COUNT=0

def require(ok, msg):
    global COUNT
    COUNT+=1
    if not ok: raise ArithmeticError(msg)

def add(a,b): return [[x+y for x,y in zip(ar,br)] for ar,br in zip(a,b)]
def scale(c,a): return [[c*x for x in row] for row in a]
def sub(a,b): return add(a,scale(F(-1),b))
def tr(a): return [list(x) for x in zip(*a)]
def mul(a,b): return [[sum((x*y for x,y in zip(row,col)),F(0)) for col in zip(*b)] for row in a]
def diag(v): return [[x if i==j else F(0) for j in range(len(v))] for i,x in enumerate(v)]
def eye(n): return diag([F(1)]*n)
def inv2(a):
    d=a[0][0]*a[1][1]-a[0][1]*a[1][0]
    require(d!=0,'invertible conditional price')
    return scale(1/d,[[a[1][1],-a[0][1]],[-a[1][0],a[0][0]]])
def psd2(a,msg):
    require(a[0][1]==a[1][0],msg+' symmetric')
    require(a[0][0]>=0 and a[1][1]>=0 and a[0][0]*a[1][1]>=a[0][1]**2,msg+' PSD')
def price(g,c,b):
    if b==1: return add(scale(F(1,2),g),c)
    return add(scale(1-F(1,b),g),scale(F(1,b),c))
def gain(h,m): return mul(mul(tr(h),inv2(m)),h)
def k(t,b): return 2*t/(t+2) if b==1 else b*t/((b-1)*t+1)

def cancellation():
    g=eye(2);c=diag([F(5,3),F(5,4)]);b=4;m=price(g,c,b)
    hs=[diag([F(s),F(1)]) for s in [-1,1]]
    phi=scale(F(1,2),add(gain(hs[0],m),gain(hs[1],m)))
    hbar=scale(F(1,2),add(hs[0],hs[1]));unweighted=gain(hbar,m)
    require(phi==diag([F(6,7),F(16,17)]),'conditional cancellation gain')
    require(unweighted[0][0]==0 and phi[0][0]>0,'unconditional zero versus conditional signal')
    psd2(sub(phi,unweighted),'refinement gain')
    cost=diag([F(0),F(0)])
    for h in hs:
        f=mul(inv2(m),h)
        cost=add(cost,scale(F(1,2),mul(mul(tr(f),c),f)))
    psd2(sub(scale(F(b),phi),cost),'automatic physical-scale cost')
    actual=diag([F(1),1-F(1,3)**b])
    psd2(sub(actual,phi),'product Markov actual defect')
    return {'b':b,'G':g,'C':c,'H_labels':hs,'M':m,'Phi':phi,'unweighted':unweighted,
            'optimal_C_cost':cost,'actual_defect':actual,
            'model':'Independent old iid sign, AR(1/2), AR(1/3); target=(old_sign*Z1,Z2).'}

def singular_noise_control():
    g=diag([F(1),F(0)]);c=[[F(2),F(1)],[F(1),F(1)]];h=[[F(1)],[F(0)]]
    psd2(sub(c,g),'conditional noise PSD')
    rows=[]
    for b in [1,2,4,8,16]:
        m=price(g,c,b); f=mul(inv2(m),h); value=gain(h,m)[0][0]
        dropped=1/m[0][0]
        require(value==(F(2,3) if b==1 else F(1)),'noise-only column cancellation')
        require(f==[[value],[-value]],'optimal conditional noise subtraction')
        require(value>dropped,'dropping ker G column loses price advantage')
        rows.append({'b':b,'gain':value,'dropped_column_gain':dropped,'f':f})
    return {'G':g,'C':c,'H':h,'rows':rows,
            'scope':'Conditional Gram algebra; do not delete zero-central-response columns before pricing.'}

def weighted_closure():
    rows=[];b=4;r=F(1)
    for n in [2,4,8,16,32]:
        mass=sum((F(1,2**j) for j in range(1,n+1)),F(0))
        ordinary=sum((F(1,2**j)*(r*2**j)**2 for j in range(1,n+1)),F(0))
        cenergy=sum((F(1,2**j)*F(1,4**j)*(r*2**j)**2 for j in range(1,n+1)),F(0))
        phi=sum((F(1,2**j)*r for j in range(1,n+1)),F(0))
        require(cenergy==r*r*mass,'weighted closure finite energy')
        require(ordinary==r*r*(2**(n+1)-2),'ordinary coefficient norm diverges')
        require(cenergy<=b*phi,'closure cost budget')
        rows.append({'N':n,'probability_mass':mass,'ordinary_squared_norm':ordinary,'C_energy':cenergy,'Phi':phi})
    return {'b':b,'labels':'p_n=2^-n, C_n=G_n=4^-n, H_n=2^-n','rows':rows,
            'limit':'E||f||^2=infinity, but E[f*C*f]=Phi=1 for b>=2.'}

def no_go():
    rows=list(product([-1,1],repeat=3));h={};var={}
    for old in [-1,1]:
        subset=[r for r in rows if r[0]==old]
        h[old]=sum((F(z1*z2,len(subset)) for _,z1,z2 in subset),F(0))
        var[old]=sum((F(z2*z2,len(subset)) for _,z1,z2 in subset),F(0))
        require(h[old]==0,'conditional response vanishes')
        require(var[old]==1,'unobserved conditional variance remains')
    for fminus,fplus in product([F(-2),F(-1),F(0),F(1),F(3)],repeat=2):
        response=sum((F(1,len(rows))*(fminus if x==-1 else fplus)*z1*z2 for x,z1,z2 in rows),F(0))
        require(response==0,'all tested old-information multipliers blind')
    return {'old_information':'X','score':'Z1','target':'Z2','conditional_H':h,'conditional_variance':var,
            'interpretation':'The theorem covers all measurable old weights; these values are finite controls.'}

def threshold_and_AR():
    threshold_rows=[]
    for b,t,tau in product([1,2,4,8,16],[F(1,64),F(1,16),F(1,4),F(1,2),F(1)],[F(1,4),F(1,2),F(1),F(2)]):
        value=k(t,b)
        require(0<=value<=(F(2,3) if b==1 else F(1)),'filter range')
        require(value<=b*t,'low-quality filter upper bound')
        if t>=tau/b:
            lower=tau/(tau+1)
            require(value>=lower,'response-weighted quality threshold')
            threshold_rows.append({'b':b,'t':t,'tau':tau,'k':value,'lower':lower})
    ar=[]
    for lam,b in product([F(0),F(1,3),F(3,4),F(15,16)],[1,2,4,8,16]):
        c=(1+lam*lam)/(1-lam*lam)
        m=F(1,2)+c if b==1 else 1-F(1,b)+c/b; phi=1/m;actual=1-lam**b
        require(phi<=actual,'AR physical defect dominates conditional price')
        require(phi==k(1/c,b), 'C-whitened filter')
        if b==2: require(phi==actual,'two-frequency price exact on AR at b=2')
        ar.append({'lambda':lam,'b':b,'C':c,'T':1/c,'Phi':phi,'actual_defect':actual})
    weak=[]
    for b in [2,4,8,16,32]:
        lam=1-F(1,b*b);c=(1+lam*lam)/(1-lam*lam);t=1/c;phi=k(t,b);actual=1-lam**b
        require(phi<=actual<=F(1,b),'perfect module can have vanishing coarse defect')
        require(t<=F(2,b*b),'conditional quality below physical threshold')
        weak.append({'b':b,'lambda':lam,'T':t,'Phi':phi,'actual':actual,'module_projection':F(1)})
    return {'threshold_rows':threshold_rows,'AR_rows':ar,'weak_quality_rows':weak}

def old_new_energy():
    d=diag([F(5,9),F(7,16)]);old=diag([F(5,9),F(0)]);phi=diag([F(0),F(7,16)])
    combined=add(old,phi)
    psd2(sub(d,combined),'old energy plus conditional new module')
    require(old[1][1]==0 and phi[0][0]==0,'both individual bounds have a null direction')
    psd2(sub(combined,scale(F(7,16),eye(2))),'joint bound fills both null directions')
    return {'actual_D':d,'old_energy':old,'new_Phi':phi,'combined':combined,'joint_lower':F(7,16),'b':2}

def pinv2(a):
    determinant=a[0][0]*a[1][1]-a[0][1]*a[1][0]
    if determinant: return inv2(a)
    trace=a[0][0]+a[1][1]
    if trace==0: return [[F(0),F(0)],[F(0),F(0)]]
    return scale(1/(trace*trace),a)

def basis_invariance():
    transforms=[[[F(2),F(1)],[F(0),F(1,3)]],[[F(1,100),F(0)],[F(0),F(7)]]]
    cases=[(eye(2),diag([F(5,3),F(5,4)]),diag([F(-1),F(1)])),
           (diag([F(1),F(0)]),diag([F(1),F(0)]),[[F(1)],[F(0)]])]
    out=[]
    for g,c,h in cases:
        for b in [1,2,4,8]:
            m=price(g,c,b);original=mul(mul(tr(h),pinv2(m)),h)
            for l in transforms:
                gp=mul(mul(tr(l),g),l);cp=mul(mul(tr(l),c),l);hp=mul(tr(l),h)
                mp=price(gp,cp,b);changed=mul(mul(tr(hp),pinv2(mp)),hp)
                require(original==changed,'old-information invertible basis invariance')
                out.append({'b':b,'G':g,'L':l,'Phi':original,'transformed_Phi':changed})
    return {'rows':out,'qualification':'Equality is a response quadratic-form identity, not a general pseudoinverse congruence formula.'}

def replica_price_guard():
    rows=[]
    for lam,m in product([F(1,3),F(1,2),F(3,4)],[2,4,8]):
        c=(1+lam*lam)/(1-lam*lam);g=F(1);cm=g+(c-g)/m
        wrong=2/(1+cm);actual=1-lam*lam;correct=2/(1+c)
        require(correct==actual,'original two-frequency AR price exact')
        require(wrong>actual,'replica averaging is not a legal lower physical cost')
        require(m*cm-(m-1)*g==c,'restore full score cost from replicas')
        off=[F(m-1,m)*lam**i for i in [1,2,3]]
        tails=[F(m-1,m)**2*lam**i for i in [2,3]]
        require(all(x>0 for x in off),'replica average loses off-center response identity')
        require(all(x>0 for x in tails),'replica average has long score correlations')
        if lam==F(1,2) and m==4:
            require(cm==F(7,6) and wrong==F(12,13) and actual==F(3,4),'specified replica false certificate')
        rows.append({'lambda':lam,'m':m,'G':g,'original_C':c,'replica_average_C':cm,
                     'incorrect_Phi2':wrong,'actual_defect':actual,'off_center_response_lags_1_2_3':off,
                     'long_score_covariance_lags_2_3':tails})
    return {'rows':rows,'scope':'Conditionally independent replicas at each center, independently redrawn given the original path. Replicas estimate G or reduce Monte Carlo error; their averaged variance cannot replace original C.'}

def two_world_loss():
    rows=[]
    states=list(product([-1,1],repeat=4))
    lam=F(1,2)
    for b,r in product([2,4],[F(-1),F(0),F(1,3),F(1)]):
        cross=F(0);noise=F(0);same_response=F(0);opposite_response=F(0);samples=[]
        for x,z,n1,n2 in states:
            s1=F(z+n1);s2=F(z+n2);u1=x*lam*(z-n1);u2=x*lam*(z-n2);f=x*r
            residual=(u1-s1*f)*(u2-s2*f)
            cross+=residual/len(states);samples.append(residual)
            noise+=(s1-s2)**2*f*f/F(2*b*len(states))
            same_response+=x*s1*u1/len(states)
            opposite_response+=x*s1*u2/len(states)
        analytic=(lam-r)**2+r*r/b
        require(cross==(lam-r)**2,'two-world conditional residual')
        require(noise==r*r/b,'two-world conditional score-noise penalty')
        require(cross+noise==analytic,'two-world exact physical fitting loss')
        require(same_response==0 and opposite_response==lam,'same-arm zero versus cross-world response')
        if r==F(1,3):require(min(samples)<0,'individual crossed losses may be negative')
        if b==2 and r==F(1,3):require(lam*lam-analytic==F(1,6),'specified optimum gain')
        rows.append({'b':b,'weight_r':r,'crossed_residual':cross,'noise_penalty':noise,'loss':analytic,
                     'source_A':lam*lam,'certified_gain':lam*lam-analytic,'smallest_sample_crossed_residual':min(samples)})
    return {'rows':rows,'old_information':'shared X','complete_central_state':'shared (X,Z)',
            'worlds':'S_i=Z+N_i, U_i=X*lambda*(Z-N_i); N1,N2 independent given (X,Z).',
            'qualification':'A finite conditional-moment identity, not an independently constructed full physical path measure. Take Hermitian parts for complex matrices.'}

def convert(x):
    if isinstance(x,F):return str(x)
    if isinstance(x,dict):return {str(k):convert(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [convert(v) for v in x]
    return x

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--record',action='store_true');args=ap.parse_args()
    groups={'conditional_cancellation':cancellation(),'singular_noise_control':singular_noise_control(),
            'weighted_closure':weighted_closure(),'true_module_no_go':no_go(),
            'quality_threshold_and_AR':threshold_and_AR(),'old_new_energy':old_new_energy(),
            'basis_invariance':basis_invariance(),'replica_price_guard':replica_price_guard(),
            'two_world_loss':two_world_loss()}
    data=convert({'scope':'Finite exact controls only; not Wilson dynamics or continuum certification.','checks_passed':COUNT,'groups':groups})
    encoded=(json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2)+'\n').encode()
    path=Path(__file__).with_name('results.json')
    if args.record:path.write_bytes(encoded)
    elif path.read_bytes()!=encoded:raise ArithmeticError('Frozen JSON differs; not overwritten.')
    print('PASS:',COUNT,'exact checks;',len(groups),'groups;','recorded' if args.record else 'compared byte-for-byte')
if __name__=='__main__':main()
