#!/usr/bin/env python3
"""Exact finite controls for cubic Ward geometry and fibre-preserving jumps.
Standard library only. No Wilson sampling or infinite-volume certification.
Default compares results.json; --record writes it. Checks survive python -O.
"""
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import argparse, json
N=0

def need(b,msg):
    global N
    N+=1
    if not b: raise ArithmeticError(msg)

def zero(m,n): return [[F(0) for _ in range(n)] for _ in range(m)]
def eye(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def trans(A): return [list(x) for x in zip(*A)]
def mm(A,B): return [[sum((a*b for a,b in zip(row,col)),F(0)) for col in zip(*B)] for row in A]
def add(A,B): return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def sub(A,B): return add(A,scale(-1,B))
def scale(c,A): return [[c*a for a in row] for row in A]
def gram(A,M=None): return mm(trans(A),mm(M,A) if M is not None else A)
def tr(A): return sum(A[i][i] for i in range(len(A)))
def psd2(A,label):
    need(A[0][1]==A[1][0],label+' symmetric')
    need(A[0][0]>=0 and A[1][1]>=0 and A[0][0]*A[1][1]>=A[0][1]**2,label+' PSD')

def cubic():
    dirs=[(1,a,b) for a,b in product([-1,1],repeat=2)]
    pair=[(0,1),(0,2),(1,2)]
    group=[]
    for perm in permutations(range(3)):
        for signs in product([-1,1],repeat=3):
            mapd=[]
            for d in dirs:
                out=tuple(signs[i]*d[perm[i]] for i in range(3))
                if out[0]<0:out=tuple(-x for x in out)
                mapd.append(dirs.index(out))
            U=zero(4,4)
            for j,i in enumerate(mapd):U[i][j]=1
            ch4=tr(U);chE=sum(perm[i]==i for i in range(3))-1
            # Off-diagonal quadratics x_i x_j under the signed permutation.
            T=zero(3,3)
            for row,(i,j) in enumerate(pair):
                col=pair.index(tuple(sorted((perm[i],perm[j]))))
                T[row][col]=signs[i]*signs[j]
            group.append((U,ch4,F(chE),tr(T)))
    need(len(group)==48,'cubic group order')
    inner=lambda i,j:sum((g[i]*g[j] for g in group),F(0))/48
    need(inner(2,2)==1,'Eg irreducible character norm')
    need(inner(3,3)==1,'T2g irreducible character norm')
    need(inner(1,2)==0,'body diagonals contain no Eg')
    need(inner(1,3)==1,'body diagonals contain one T2g')
    need(sum((g[1] for g in group),F(0))/48==1,'one scalar')
    PE=zero(4,4);PT=zero(4,4);PA=zero(4,4)
    for U,c4,cE,cT in group:
        PE=add(PE,scale(F(2,48)*cE,U))
        PT=add(PT,scale(F(3,48)*cT,U))
        PA=add(PA,scale(F(1,48),U))
    need(PE==zero(4,4),'Eg projector is exactly zero')
    need(add(PA,PT)==eye(4),'A1+T2 resolves body-diagonal space')
    need(mm(PA,PA)==PA and mm(PT,PT)==PT,'projector idempotence')
    B=[[F(1),F(d[0]*d[1]),F(d[0]*d[2]),F(d[1]*d[2])] for d in dirs]
    need(gram(B)==scale(4,eye(4)),'explicit scalar/T2 basis orthogonal')
    cE=[[F(1),F(1)],[-1,1],[0,-2]]
    for col in zip(*cE):
        # Hf has coefficient 2 times sum of six face coefficients = 4 sum f_i.
        h=4*sum(col)
        need(h==0,'H kills each zero-momentum diagonal shear')
        rectangles=[2*x for x in col]
        folded=[col[i]+col[j] for i,j in pair]
        need(sum(x*x for x in rectangles+folded)>0,'I-family retains an Eg direction')
    return {'group_order':48,'body_diagonal_labels':dirs,'multiplicities':{'A1g':1,'Eg':0,'T2g':1},'Eg_projector':PE,'A1_projector':PA,'T2_projector':PT,'explicit_A1_T2_basis':B,'Eg_source_basis':cE}

def symmetry_projection():
    W=[[F(1),F(1)],[-1,1],[0,-2]]
    U=[[F(1,2),F(-1,3)] for _ in range(3)]
    Z=add(W,U)
    ones=[[F(1) for _ in range(3)] for _ in range(3)]
    Pi=sub(eye(3),scale(F(1,3),ones))
    P=add(scale(F(1,4),eye(3)),scale(F(1,6),ones))
    cost=add(scale(F(1,3),eye(3)),scale(F(8,9),ones))
    need(mm(Pi,Pi)==Pi,'Eg projection idempotent')
    need(mm(P,Pi)==mm(Pi,P),'physical transfer commutes with symmetry projection')
    need(mm(sub(eye(3),P),cost)==P,'cost is P/(I-P)')
    projected=mm(Pi,Z)
    need(projected==W,'projection removes scalar contamination')
    need(mm(trans(projected),W)==mm(trans(Z),W),'all target responses retained')
    dK=sub(gram(Z),gram(projected));dJ=sub(gram(Z,cost),gram(projected,cost))
    psd2(dK,'Gram reduction');psd2(dJ,'physical inverse-cost reduction')
    need(gram(sub(W,projected))==zero(2,2),'approximation error removed')
    return {'W':W,'Z':Z,'Pi_Eg':Pi,'P':P,'intrinsic_cost':cost,'Gram_saved':dK,'inverse_cost_saved':dJ}

def finite_jump():
    states=list(product([0,1],[-1,1],[-1,1]))
    raw=[F(2+c+eps) for c,eps,phi in states]
    mu=[x/sum(raw) for x in raw]
    n=len(states);K=zero(n,n);T=zero(n,n)
    target=[]
    for i,(c,eps,phi) in enumerate(states):
        target.append(eps-F(1,2+c))
        j=states.index((c,-eps,phi));acc=min(F(1),raw[j]/raw[i])
        K[i][j]=acc;K[i][i]=1-acc
        for newphi in [-1,1]:T[i][states.index((c,eps,newphi))]=F(1,2)
    def dot(f,g):return sum((p*x*y for p,x,y in zip(mu,f,g)),F(0))
    def action(A,f):return [sum((a*x for a,x in zip(row,f)),F(0)) for row in A]
    for i in range(n):
        need(sum(K[i])==1 and sum(T[i])==1,'kernel stochastic')
        for j in range(n):need(mu[i]*K[i][j]==mu[j]*K[j][i],'jump detailed balance')
    need(action(T,target)==target,'within-component update misses hidden branch')
    for basis in range(n):
        g=[F(i==basis) for i in range(n)]
        s=[a-b for a,b in zip(g,action(T,g))]
        need(dot(s,target)==0,'all within-component scores miss target')
    score=[a-b for a,b in zip(target,action(K,target))]
    for c in [0,1]:
        need(sum((mu[i]*score[i] for i,s in enumerate(states) if s[0]==c),F(0))==0,'jump score centred given old information')
        need(sum((mu[i]*target[i] for i,s in enumerate(states) if s[0]==c),F(0))==0,'target not predicted by old information')
    response=dot(score,target);cost=dot(score,score);variance=dot(target,target)
    direct=sum((mu[i]*K[i][j]*(target[j]-target[i])**2 for i in range(n) for j in range(n)),F(0))/2
    need(response==direct,'jump Dirichlet identity')
    need(response==F(6,5),'jump response')
    need(cost==F(26,15),'jump cost')
    need(variance==F(5,6),'target conditional variance')
    lower=response**2/cost
    need(lower==F(54,65) and lower<=variance,'jump certificate')
    need(lower/variance==F(324,325),'fraction recovered')
    need(max(abs(x) for x in score)<=2*max(abs(x) for x in target),'bounded finite-jump score')
    return {'states':states,'probabilities':mu,'old_information':'first coordinate c','hidden_branch':'epsilon','within_component_kernel':T,'jump_kernel':K,'target':target,'jump_score':score,'response':response,'score_squared':cost,'conditional_variance':variance,'projection_lower':lower,'recovered_fraction':lower/variance,'scope':'Finite reversible model only; not a Wilson fibre or physical spectrum.'}

def encode(x):
    if isinstance(x,F):return str(x)
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [encode(v) for v in x]
    return x

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--record',action='store_true');args=ap.parse_args()
    out={'scope':'Finite group, matrix and reversible-kernel controls. No Wilson production or continuum proof.','groups':{'cubic_representation':cubic(),'symmetry_projection':symmetry_projection(),'finite_fibre_jump':finite_jump()}}
    out['explicit_checks']=N
    data=(json.dumps(encode(out),ensure_ascii=False,sort_keys=True,indent=2)+'\n').encode()
    path=Path(__file__).with_name('results.json')
    if args.record:path.write_bytes(data)
    elif path.read_bytes()!=data:raise ArithmeticError('Reference differs')
    print('PASS: %d exact checks; %s'%(N,'recorded' if args.record else 'byte-for-byte comparison'))
if __name__=='__main__':main()
