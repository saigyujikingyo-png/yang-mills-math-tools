"""Exact finite reversible four-arc controls, including tests of both signs."""
from fractions import Fraction as F
from itertools import product
import sympy as sp

def matrix_power(p,n):
    return (p**n).tolist()

def control():
    pi=list(map(F,("1/10","2/10","3/10","4/10")))
    n=len(pi)
    P=sp.Matrix([[sp.Rational(pi[z],2)+(sp.Rational(1,2) if x==z else 0)
                  for z in range(n)] for x in range(n)])
    trans={i:[[F(v) for v in row] for row in matrix_power(P,i)] for i in (1,2,3,4,6,8,12,16,24)}
    def k(t,x,y):return trans[t][x][y]/pi[y]
    f=[-2,1,0,2];g=[1,1,-2,0];a=[0,1,1,-1];b=[-1,0,2,1]
    label=[0,0,1,1]
    outcomes={}
    for q in (1,2):
        m=2*q;z0=sum(trans[8*q][x][x] for x in range(n))
        for gated in (False,True):
            cats=(0,1) if gated else (None,)
            mass={}; vf={};vg={}; numer={};vpath={};vwave={};vcap={}
            for cat in cats:
                for x,z in product(range(n),repeat=2):
                    key=(cat,x,z)
                    w=[pi[y]*k(q,x,y)*k(q,y,z)*(cat is None or label[y]==cat) for y in range(n)]
                    total=sum(w);mass[key]=pi[x]*pi[z]*total*k(3*m,x,z)/z0
                    vf[key]=sum(s*h for s,h in zip(w,f))/total
                    vg[key]=sum(s*h for s,h in zip(w,g))/total
                    numer[key]=F(0);vcap[key]=F(0)
                    if q==2:
                        pf=[sum(trans[1][y][i]*f[i] for i in range(n)) for y in range(n)]
                        vwave[key]=sum(s*h for s,h in zip(w,pf))/total
                        vpath[key]=sum(pi[y]*k(2,x,y)*k(2,y,z)*(cat is None or label[y]==cat)*
                           sum(pi[i]*f[i]*(k(1,x,i)*k(1,i,y)/k(2,x,y)
                              +k(1,y,i)*k(1,i,z)/k(2,y,z))/2 for i in range(n))
                           for y in range(n))/total
            assert sum(mass.values())==1
            cost=F(0);rawf=F(0);rawg=F(0);clip_cost=F(0);clip_loss=F(0)
            for x,z,xx,zz in product(range(n),repeat=4):
                edges=((x,z),(xx,z),(xx,zz),(x,zz))
                s=F((a[x]-a[xx])*(b[z]-b[zz])+(b[x]-b[xx])*(a[z]-a[zz]),8)
                for cat in cats:
                    p=pi[x]*pi[z]*pi[xx]*pi[zz]/z0
                    for i,j in edges:
                        p*=sum(pi[h]*k(q,i,h)*k(q,h,j)*(cat is None or label[h]==cat) for h in range(n))
                    j0=(cat,x,z)
                    cap=min([F(1)]+[1/k(3*m,i,j) for i,j in edges])
                    numer[j0]+=p*s;vcap[j0]+=p*s*cap
                    clip_cost+=p*s*s*cap;clip_loss+=p*(1-cap)
                    delta=lambda u:u[cat,x,z]-u[cat,xx,z]+u[cat,xx,zz]-u[cat,x,zz]
                    rawf+=p*s*delta(vf)/4;rawg+=p*s*delta(vg)/4
                    cost+=p*s*s
            methods=[(cat,i,j) for cat in cats for i,j in product(range(n),repeat=2)]
            def response(u):return sum(numer[key]*u[key] for key in methods)
            rf,rg=response(vf),response(vg)
            assert cost>0 and rawf==rf and rawg==rg
            for cat in cats:
                for i in range(n):
                    for tab in (numer,vcap):
                        assert sum(tab[cat,i,j] for j in range(n))==0
                        assert sum(tab[cat,j,i] for j in range(n))==0
            ww={key:mass[key]*z0/k(3*m,key[1],key[2]) for key in methods}
            assert sum(ww.values())==1
            clipped_norm=sum((z0*vcap[key])**2/ww[key] for key in methods)
            assert clipped_norm<=z0*cost
            S=lambda t:sum(trans[t][i][i] for i in range(n))-1
            assert (z0*clip_loss)**2<=16*(1+S(2*m))*S(6*m)
            def residual(values):
                out={}
                for cat in cats:
                    cells=[(cat,x,z) for x,z in product(range(n),repeat=2)]
                    design=sp.Matrix([[int(x==l) for l in range(n)]+[int(z==r) for r in range(n-1)]
                                      for _,x,z in cells])
                    diag=sp.diag(*[mass[c] for c in cells])
                    vals=sp.Matrix([values[c] for c in cells])
                    fit=design*((design.T*diag*design).inv()*(design.T*diag*vals))
                    out.update({c:F(y) for c,y in zip(cells,vals-fit)})
                return out
            vfres=residual(vf);vgres=residual(vg)
            def inner(u,v):return sum(mass[c]*u[c]*v[c] for c in methods)
            true_cross=inner(vfres,vgres)
            rank_cross=rf*rg/cost
            left=inner(vfres,vfres)-rf*rf/cost;right=inner(vgres,vgres)-rg*rg/cost
            assert left>=0 and right>=0 and (true_cross-rank_cross)**2<=left*right
            result=dict(signed_piece=str(rank_cross),full_cross=str(true_cross),score_cost=str(cost))
            if q==1 and not gated:
                assert rf!=0
                h={c:vgres[c]-rg/rf*vfres[c] for c in methods}
                lam=1
                while inner(vfres,vfres)-lam*lam*inner(h,h)>=0:lam*=2
                result["opposite_sign"]={"multiplier":lam,"piece":str(rf*rf/cost),
                                          "full":str(inner(vfres,vfres)-lam*lam*inner(h,h))}
            if q==2:
                v1,v2=response(vpath),response(vwave)
                assert v1!=v2
                result["in_arc_and_central_Pf"]=[str(v1),str(v2)]
            outcomes[f"q{q}_prefix{int(gated)}"]=result
    # A hidden fair binary bit can carry the entire signed covariance.
    h=F(301*12,16);tail=F(42,100)**24;fee=16*h*tail
    raw=F("0.000037199");target=F("0.000020")
    n=F("0.000005516");w=F("0.54822")
    gain=(raw-fee-target)**2/(n*w)
    assert fee<F("0.00000327892") and gain>F("0.00006407")
    return dict(controls=outcomes,static_fee=str(fee),conditional_share=float(gain))

if __name__=="__main__":
    import json
    print(json.dumps(control(),indent=2))

