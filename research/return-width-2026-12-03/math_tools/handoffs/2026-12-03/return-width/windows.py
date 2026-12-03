"""Validate the paired, unequal arms on a 20-step ring by exact conditioning."""
from itertools import product
from fractions import Fraction as Q
from math import prod
import argparse
import json


def psd(a):
    return a[0][0]>=0 and a[1][1]>=0 and a[0][1]==a[1][0] and a[0][0]*a[1][1]>=a[0][1]**2


def gram(l,d):
    if len(d)!=2*l or min(d)<0:raise ValueError('Need two windows of nonnegative step losses.')
    a=[[Q(min(l,max(0,(r+1)*l-j)),l) for j in range(2*l)] for r in range(2)]
    return tuple(sum(x*y*z for x,y,z in zip(a[i],a[j],d)) for i,j in [(0,0),(0,1),(1,1)])


def screen(l,q,b,g,share):
    x,y,z=g
    if not psd([[x,y],[y,z]]) or min(x,y,z)<0 or x>y or y>z:
        raise ValueError('A true two-window Gram must be PSD with 0 <= G11 <= G12 <= G22.')
    row=1+4*q/(1-q)
    cap=b*min(Q(1,l),row/l**2)
    gate=[[cap-share*x,-share*y],[-share*y,cap-share*z]]
    t=share*l*(x+z)
    s=share*l**2*(x+2*y+z)/row
    return dict(gram=list(map(str,g)),absolute_cap=str(cap),budget_needed=str(max(t,s)),
                scalar_identity_pass=psd(gate),trace_pass=t<=b,same_sign_pass=s<=b,
                reject_all_direction_guarantee=not psd(gate) or max(t,s)>b,
                claim_if_passed=False)


def ring(T,pos):
    # T is a positive diagonal rescaling of [[3,1],[1,3]].
    assert T[0][0]*T[1][1]==9*T[0][1]**2 and T[0][1]==T[1][0]
    def mm(A,B):
        return [[sum(A[i][h]*B[h][j] for h in range(2)) for j in range(2)] for i in range(2)]
    P=[[[1,0],[0,1]]]
    for j in range(20):P.append(mm(P[-1],T))
    def mean(A,B,j):
        return Q(sum(P[j+pos][A][h]*(1-2*h)*P[10+j-pos][h][B] for h in range(2)),
                 P[10+2*j][A][B])
    # Sum out the inner 10-step arm. The entire inner arm remains known in W*.
    # Outer path b, X_11,...,X_19, a with b=X_10, a=X_0.
    f={(a,b,j):mean(a,b,j) for a,b in product(range(2),repeat=2) for j in range(5)}
    paths=list(product(range(2),repeat=11))
    weights=[P[10][v[10]][v[0]]*prod(T[r][t] for r,t in zip(v,v[1:])) for v in paths]
    Z=sum(weights)
    assert Z==P[20][0][0]+P[20][1][1]
    def ip(l,r):return sum(x*y*w for x,y,w in zip(l,r,weights))/Z
    F=[[f[v[10-j],v[j],j] for v in paths] for j in range(5)]
    def subtract(l,r):return [x-y for x,y in zip(l,r)]
    def R(l):
        sums={}; mass={}
        for x,w,v in zip(l,weights,paths):
            key=(v[10],v[0])
            sums[key]=sums.get(key,0)+x*w
            mass[key]=mass.get(key,0)+w
        avg={key:sums[key]/mass[key] for key in sums}
        return [x-avg[v[10],v[0]] for x,v in zip(l,paths)]
    assert not any(R(F[0]))
    inc=[subtract(F[i],F[i+1]) for i in range(4)]
    d=[ip(u,u) for u in inc]
    assert all(d)
    assert all(ip(inc[i],inc[j])==0 for j in range(4) for i in range(j))
    assert all(ip(F[j],F[j])-ip(F[j+1],F[j+1])==d[j] for j in range(4))
    r=[R(l) for l in F[1:]]
    K=[[ip(x,y) for y in r] for x in r]
    b=[K[i][i] for i in range(4)]
    q=Q(1,2)
    h=lambda x:2*q**x/(1+q**(2*x))
    for j in range(4):
        for i in range(j):
            assert K[i][j]**2<=h(j-i)**2*b[i]*b[j]
            assert max(b[i],b[j])*(1-h(j-i)**2)<=sum(d[i+1:j+1])
    lam=[[Q(1),Q(1,2),Q(0),Q(0)],[Q(1),Q(1),Q(1),Q(1,2)]]
    G=[[sum(x*y*w for x,y,w in zip(a,c,d)) for c in lam] for a in lam]
    target=[[F[0][i]-(F[2*r+1][i]+F[2*r+2][i])/2 for i in range(len(paths))] for r in range(2)]
    assert G==[[ip(x,y) for y in target] for x in target]
    assert G[0][1]!=0 and psd(G)
    assert gram(2,d)==(G[0][0],G[0][1],G[1][1])
    proj=list(map(R,target))
    C=[[ip(x,y) for y in proj] for x in proj]
    assert C==[[sum(K[i][j] for i in (2*a,2*a+1) for j in (2*c,2*c+1))/4 for c in range(2)] for a in range(2)]
    assert C[0][1]!=0 and psd(C)
    def diff(A,B):
        return [[A[i][j]-B[i][j] for j in range(2)] for i in range(2)]
    B0=[[sum(b)/2,0],[0,sum(b)/2]]
    B1=[[5*sum(b[:2])/4,0],[0,5*sum(b[2:])/4]]
    assert all(psd(diff(A,C)) for A in (G,B0,B1))
    assert 2*(C[0][0]+C[1][1])<=sum(b)
    assert 4*sum(map(sum,C))<=5*sum(b)
    # A dictionary with two identical copies of one trial, C^dagger=ones/(4*norm).
    v=[ip(proj[0],x) for x in target]
    rank1=[[sum(v[i]*v[j]/(4*C[0][0]) for _ in range(4)) for j in range(2)] for i in range(2)]
    assert psd(diff(C,rank1))
    # A trial seen entirely by the exterior has nonzero pairing with the window.
    # One weighting gives sum(lambda*d), the Gram diagonal uses lambda squared.
    assert not any(R(F[0])) and ip(F[0],target[0])==sum(x*y for x,y in zip(lam[0],d))
    assert ip(F[0],target[0])>G[0][0]
    return dict(paths=len(paths),position=pos,truth_cross=str(G[0][1]),joint_cross=str(C[0][1]),
                ratios=[str(C[i][i]/G[i][i]) for i in range(2)])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--window',type=int)
    parser.add_argument('--q',type=Q)
    parser.add_argument('--budget',type=Q)
    parser.add_argument('--gram',type=Q,nargs=3,metavar=('G11','G12','G22'))
    parser.add_argument('--losses',type=Q,nargs='+')
    parser.add_argument('--share',type=Q,default=Q(1,4))
    a=parser.parse_args()
    if any(i is not None for i in [a.window,a.q,a.budget,a.gram,a.losses]):
        if not (a.window and a.window>0 and a.q is not None and 0<=a.q<1
                and a.budget is not None and a.budget>=0 and bool(a.gram)!=bool(a.losses) and a.share>0):
            parser.error('Need window>0, 0<=q<1, budget>=0, Gram or step losses and positive share.')
        try:
            g=a.gram or gram(a.window,a.losses)
            info=screen(a.window,a.q,a.budget,g,a.share)
        except ValueError as e:parser.error(str(e))
        print(json.dumps(info,sort_keys=True))
        return
    w=10
    g=gram(w,[Q(1)]+[Q(0)]*9+[Q(1,4)]+[Q(0)]*9)
    info=screen(w,Q(1,2),Q(12),g,Q(1,4))
    assert info['trace_pass'] and info['scalar_identity_pass'] and not info['same_sign_pass']
    assert info['reject_all_direction_guarantee'] and info['budget_needed']=='85/4'
    slope=Q(513947,1183152)
    assert slope<Q(7,16)
    assert Q(7,2)-4*slope-1>Q(3,4)
    examples=[ring([[3,1],[1,3]],3),ring([[9,2],[2,4]],4)]
    print(json.dumps(dict(examples=examples,minimum_line_power=str(Q(5,2)-4*slope),rejection=info),sort_keys=True))


if __name__=="__main__":main()
