"""Cross-check the fourth-order magnetic and kinetic scalar coefficients on cubic grids."""
import numpy as np
from jet import Probe, representations
from itertools import combinations, product


def fields(p):
    l = 4*np.sin(p/2)**2
    c = 1-l/2
    ss = l*(1-l/4)
    u = np.sum(l, axis=-1)
    g = 1/np.sqrt(u*(u+4))
    gp = -(u+2)*g**3
    gpp = (2*(u+2)**2+4)*g**5
    gppp = -6*(u+2)*((u+2)**2+6)*g**7
    m = (1-l/u[..., None])*(1/12+(1-l/4)/u[..., None])
    return l,c,ss,u,g,gp,gpp,gppp,m


def raw(p, X, C, R):
    l,c,ss,u,g,gp,gpp,gppp,m = fields(p)
    D = 0.
    for i in range(3):
        d4 = np.trace(np.linalg.matrix_power(X[i], 4)).real
        D += d4*(16*ss[i]**2*gppp+48*ss[i]*c[i]*gpp+
                 (12*c[i]**2-16*ss[i])*gp-2*c[i]*g)/24
    sym = D
    for i,j in combinations(range(3),2):
        A,B = X[i], X[j]
        f = np.linalg.norm(A@B-B@A)**2/C
        sym += (np.trace(A@A@B@B).real-C*f/6)*(
             gp*c[i]*c[j]+2*gpp*(ss[i]*c[j]+ss[j]*c[i])+4*gppp*ss[i]*ss[j])
    out = sym
    for i,j in combinations(range(3),2):
        f = np.linalg.norm(X[i]@X[j]-X[j]@X[i])**2/C
        x = C*(gp*c[i]*c[j]/6+gpp*(ss[i]*c[j]+ss[j]*c[i])/3)
        x -= g/4*(R*(l[i]+l[j])+C*(c[i]+c[j]))
        x += C*gp*(-(ss[i]+ss[j])/4+(4-l[i])*(4-l[j])/8)
        x += C*g*(m[i]+m[j])
        x -= C/2*((c[i]+c[j])*g/u+2*(ss[i]+ss[j])*(gp/u-g/u**2))
        out += x*f
    return out


def cube(n, C=8, R=3):
    a = 2*np.pi*np.arange(n//2+1)/n
    weight = np.full(len(a),2/n)
    weight[0] = 1/n
    if n%2 == 0:
        weight[-1] = 1/n
    k = v = 0.
    for i, x in enumerate(a):
        p = np.stack(np.meshgrid([x],a,a,indexing="ij"),axis=-1).reshape(-1,3)
        w = weight[i]*np.multiply.outer(weight,weight).reshape(-1)
        if i == 0:
            p,w = p[1:],w[1:]
        l,c,ss,u,g,gp,gpp,gppp,m = fields(p)
        sig = np.sum(ss,axis=-1)
        b = R/2*(1-2*u*g/3)-C/8+C*u*g/18
        kinetic = b+C*(u+2)*g*((-1/12+3/u-sig/u**2)/6-4*sig*g**4/3)
        pot = 0
        for j,h in combinations(range(3),2):
            pot += C*(gp*c[:,j]*c[:,h]/6+gpp*(ss[:,j]*c[:,h]+ss[:,h]*c[:,j])/3)
            pot -= g/4*(R*(l[:,j]+l[:,h])+C*(c[:,j]+c[:,h]))
            pot += C*gp*(-(ss[:,j]+ss[:,h])/4+(4-l[:,j])*(4-l[:,h])/8)
            pot += C*g*(m[:,j]+m[:,h])
            pot -= C/2*((c[:,j]+c[:,h])*g/u+2*(ss[:,j]+ss[:,h])*(gp/u-g/u**2))
        k += w@kinetic
        v += w@pot/3
    k += (R/2-C/8)/n**3
    k -= C*np.log(n)/(8*np.pi**2)
    v -= C*5*np.log(n)/(48*np.pi**2)
    return np.array([k, 2*v, 2*(k+v)])


def check():
    rng = np.random.default_rng(74)
    for name,gen in representations():
        probe = Probe(gen,74)
        worst = 0.
        for p in list(rng.uniform(.025,np.pi,(4,3))) + [np.array([0.,.4,np.pi])]:
            true = np.mean([probe.coefficient(p*np.array(sign))
                            for sign in product([-1,1],repeat=3)])
            value = raw(p,probe.X,probe.C,probe.R)
            worst = max(worst, abs(true-value)/(1+abs(value)))
        print(name,"C",round(probe.C,9),"R",round(probe.R,9),"error",f"{worst:.2e}")
        assert worst < 1.e-11
    target = np.array([.57693609866,-.483138709673,.670733487647004])
    residuals = np.stack([cube(n)-target for n in (16,32,64,128)])
    assert np.max(abs(residuals[-1]))<1.e-4
    assert np.max(abs(residuals[1:]/residuals[:-1])) < .3
    print("cubic finite parts at 128",np.round(target+residuals[-1],9))

if __name__ == "__main__":
    check()
