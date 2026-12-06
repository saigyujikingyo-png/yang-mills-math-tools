"""Finite Peter-Weyl compression of Neon's SU(2)^3/Ad three-loop model.

This is a reduced toy lattice, not the required even spatial Wilson box.
The 6j/9j input formula is audited on explicit reduced elements, vacuum
moments and compressed commutators. Floating spectra have no spin-tail bound.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse,json,math,time
import numpy as np
import sympy as s
from sympy.physics.wigner import wigner_6j,wigner_9j
from scipy.linalg import eigh
from scipy.special import ive

PAIRS=((0,1,2),(2,0,1),(1,2,0)) # 13,01,30, all cyclic orders

def triangle(a,b,c):return abs(a-b)<=c<=a+b

def labels(N):
    result=[]
    for js in product(range(N+1),repeat=3):
        for ks in product(*(range(j+1) for j in js)):
            if triangle(*ks):result.append(js+ks)
    return result

def js_neighbours(j,N):
    return [J for J in range(max(0,j-2),min(N,j+2)+1)
            if (J-j)%2==0 and abs(j-2)<=J<=j+2]

@lru_cache(None)
def scalar_exact(j,J,k):
    if k>min(j,J) or J not in js_neighbours(j,max(j,J)):return s.S.Zero
    return (-1)**((j+J)//2+k+1)*s.sqrt((j+1)*(J+1))*wigner_6j(
        s.Rational(J,2),s.Rational(J,2),k,s.Rational(j,2),s.Rational(j,2),1)

@lru_cache(None)
def reduced_exact(j,k,J,K):
    if k>j or K>J or abs(k-K)>2 or (k-K)%2 or not triangle(k,K,2):return s.S.Zero
    if J not in js_neighbours(j,max(j,J)):return s.S.Zero
    return s.sqrt(15*(j+1)*(J+1)*(2*k+1)*(2*K+1))*wigner_9j(
        1,1,2,s.Rational(j,2),s.Rational(j,2),k,s.Rational(J,2),s.Rational(J,2),K)

@lru_cache(None)
def angular(ka,kb,kc,Ka,Kb):
    if not triangle(Ka,Kb,kc):return s.S.Zero
    try:return (-1)**(ka+Kb+kc)*wigner_6j(Ka,Kb,kc,kb,ka,2)
    except ValueError:return s.S.Zero

@lru_cache(None)
def reduced(j,k,J,K):return float(reduced_exact(j,k,J,K))

@lru_cache(None)
def angfloat(ka,kb,kc,Ka,Kb):return float(angular(ka,kb,kc,Ka,Kb))

def build(N):
    if N>4:
        raise ValueError('Audited dense implementation is capped at jmax=2; use block-sparse storage and a new resource audit for larger cutoffs.')
    start=time.perf_counter();lab=labels(N);idx={v:i for i,v in enumerate(lab)};dim=len(lab)
    X=[np.zeros((dim,dim)) for _ in range(3)]
    for col,state in enumerate(lab):
        js=state[:3];ks=state[3:]
        for a in range(3):
            for J in js_neighbours(js[a],N):
                if ks[a]>J:continue
                new=list(state);new[a]=J;row=idx[tuple(new)]
                X[a][row,col]=float(scalar_exact(js[a],J,ks[a]))
    Ys=[];Ws=[]
    for a,b,c in PAIRS:
        Y=np.zeros((dim,dim))
        for col,state in enumerate(lab):
            js=state[:3];ks=state[3:]
            for Ja,Jb in product(js_neighbours(js[a],N),js_neighbours(js[b],N)):
                for Ka,Kb in product(range(max(0,ks[a]-2),min(Ja,ks[a]+2)+1),
                                     range(max(0,ks[b]-2),min(Jb,ks[b]+2)+1)):
                    if (Ka-ks[a])%2 or (Kb-ks[b])%2 or not triangle(Ka,Kb,ks[c]):continue
                    v=reduced(js[a],ks[a],Ja,Ka)*reduced(js[b],ks[b],Jb,Kb)*angfloat(ks[a],ks[b],ks[c],Ka,Kb)
                    if not v:continue
                    new=list(state);new[a]=Ja;new[b]=Jb;new[a+3]=Ka;new[b+3]=Kb
                    row=idx[tuple(new)];Y[row,col]=v
        W=np.eye(dim)/4+(X[a]+X[b])/4-(X[a]@X[b])/12+Y/6
        Ys.append(Y);Ws.append(W)
    return lab,X,Ys,Ws,{'seconds':time.perf_counter()-start,
        'reduced_cache':reduced_exact.cache_info().currsize}

def checks(N,lab,X,Y,Ws):
    dim=len(lab);v0=lab.index((0,0,0,0,0,0));s1=lab.index((2,2,0,2,2,0)) if N>=2 else None
    exact={'X_half_scalar':str(scalar_exact(1,1,0)),
           'X_half_vector':str(scalar_exact(1,1,1)),
           'Y_vacuum_to_22':str(s.simplify(reduced_exact(0,0,2,2)**2*angular(0,0,0,2,2)))}
    assert exact=={'X_half_scalar':'1','X_half_vector':'-1/3','Y_vacuum_to_22':'sqrt(5)'},exact
    moments=[]
    for W in Ws:
        ev=eigh(W,eigvals_only=True)
        moments.append({'vacuum_mean':float(W[v0,v0]),'vacuum_second':float(np.dot(W[:,v0],W[:,v0])),
                        'symmetry_max_error':float(np.max(abs(W-W.T))),
                        'spectral_min':float(ev[0]),'spectral_max':float(ev[-1])})
        assert np.max(abs(W-W.T))<2e-14
        assert ev[0]>=-1-1e-13 and ev[-1]<=1+1e-13
        assert abs(W[v0,v0]-.25)<1e-14 and abs(np.dot(W[:,v0],W[:,v0])-1/3)<1e-14
    com=Ws[0]@Ws[1]-Ws[1]@Ws[0]
    inner=[i for i,st in enumerate(lab) if max(st[:3])<=N-2]
    double=float(np.max(np.abs(com[np.ix_(inner,inner)]))) if inner else 0
    single=float(np.max(np.abs(com[:,inner]))) if inner else 0
    assert double<1e-13
    return {'exact_reduced_elements':exact,'faces':moments,'inner_dimension':len(inner),
            'full_commutator_max':float(np.max(abs(com))),
            'inner_double_compression_commutator_max':double,
            'inner_single_compression_commutator_max':single}

def blocks(lab):
    result={}
    for i,st in enumerate(lab):
        key=tuple(v%2 for v in st)
        result.setdefault(key,[]).append(i)
    return result

def spectra(N,lab,Ws,betas):
    a=np.array(lab);groups=blocks(lab);results=[]
    for beta in betas:
        root=np.sqrt(np.prod(ive(a[:,:3]+1,beta)/ive(1,beta),axis=1))
        backgrounds=[]
        for k1,k3 in product((0,1),repeat=2):
            eps=(1,(-1)**k1,(-1)**k3)
            W=sum(x*y for x,y in zip(eps,Ws))
            D=np.diag(np.diag(W));B=abs(W-D)+D
            evaluated={}
            for name,mat in [('true',W),('metzler',B)]:
                spec_by_sign={0:[],1:[]};largest_blocks={0:None,1:None}
                negative_eigenvalue_roundoff=0.;negative_eigenvalue_count=0
                for key,ix in groups.items():
                    if key[2]:continue # C0-even only
                    wb,u=eigh(mat[np.ix_(ix,ix)]);rb=root[ix]
                    # A~Khalf exp(beta W) Khalf; safe common <=3 physical bound
                    # Shadow uses a common row bound within this background.
                    shift=3. if name=='true' else float(np.max(np.sum(abs(mat),axis=1)))
                    T=(rb[:,None]*u)@np.diag(np.exp(beta*(wb-shift)))@(u.T*rb[None,:])
                    eig=eigh(T,eigvals_only=True)
                    negative_eigenvalue_roundoff=max(negative_eigenvalue_roundoff,max(0.,float(-eig[0])))
                    negative_eigenvalue_count+=int(np.sum(eig<0))
                    assert eig[0]>=-1e-12*max(eig[-1],1e-300)
                    eig=np.maximum(eig,0.)
                    logs=np.log(eig[eig>0])+beta*shift
                    spec_by_sign[key[1]].extend(logs.tolist())
                    top=float(logs[-1])
                    if largest_blocks[key[1]] is None or top>largest_blocks[key[1]]['log_top']:
                        largest_blocks[key[1]]={'key':key,'log_top':top,'dimension':len(ix)}
                shiftall=max(max(x) for x in spec_by_sign.values())
                data={str(h):np.exp(np.array(v)-shiftall) for h,v in spec_by_sign.items()}
                ratio=math.exp(max(spec_by_sign[1])-max(spec_by_sign[0]))
                times={}
                for t in (2,4):
                    zplus=float(np.sum(data['0']**t));zminus=float(np.sum(data['1']**t))
                    times[str(t)]={'Zplus_scaled':zplus,'Zminus_scaled':zminus,'p_odd':zminus/(zplus+zminus),
                                  'log_total':t*shiftall+math.log(zplus+zminus)}
                evaluated[name]={'rho_odd_even':ratio,'top_blocks':largest_blocks,'times':times,
                    'negative_scaled_eigenvalues_clipped':negative_eigenvalue_count,
                    'largest_negative_scaled_eigenvalue_magnitude':negative_eigenvalue_roundoff,
                    'seam_positivity_diagnostic':{'violated_by_rho_gt_one':bool(ratio>1+1e-12),
                        'times_with_p_above_half':[t for t,d in times.items() if d['p_odd']>.5+1e-12]}}
            backgrounds.append({'k1':k1,'k3':k3,'signs':eps,'evaluated':evaluated})
        aggregates={}
        for name in ('true','metzler'):
            aggregate={}
            for t in ('2','4'):
                logs=[b['evaluated'][name]['times'][t]['log_total'] for b in backgrounds]
                maximum=max(logs);weights=np.exp(np.array(logs)-maximum);weights/=weights.sum()
                aggregate[t]={'background_weights':[float(x) for x in weights],
                    'weighted_p_odd':float(sum(w*b['evaluated'][name]['times'][t]['p_odd'] for w,b in zip(weights,backgrounds)))}
            aggregates[name]=aggregate
        results.append({'beta':beta,'backgrounds':backgrounds,'aggregates':aggregates})
    return results

def main():
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs='+',default=[2,3]);p.add_argument('--beta',type=float,nargs='+',default=[1,4,8]);p.add_argument('--output');args=p.parse_args()
    out={'scope':'Finite compressed one-site three-loop toy model; four backgrounds; C0-even, both C3 parities, all C1/inversion blocks; no physical mass-gap or spin-tail certificate','cases':[]}
    for N in args.N:
        lab,X,Y,Ws,meta=build(N);out['cases'].append({'doubled_spin_cutoff':N,'spin_cutoff':N/2,'dimension':len(lab),
            'blocks':len(blocks(lab)),'build':meta,'checks':checks(N,lab,X,Y,Ws),'spectra':spectra(N,lab,Ws,args.beta)})
        if args.output:Path(args.output).write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'N':N,'dimension':len(lab),'checks':out['cases'][-1]['checks'],'build':meta}),flush=True)
    if not args.output:print(json.dumps(out,indent=2))

if __name__=='__main__':main()
