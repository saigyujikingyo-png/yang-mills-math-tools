"""Offline rational enclosures of the Wilson SU(2) constants. See FINITE.md."""
from fractions import Fraction as F
from math import prod, factorial, isqrt

NODES = (256,255,254,250,246,241,234,226,217,207,196,184,171,158,
         143,128,112,96,79,62,44,27,9)
B = 2**192


def require(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


def machin():
    def at(q, last):
        return sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(last+1))
    lower = 16*at(5, 53) - 4*at(239, 16)
    upper = 16*at(5, 54) - 4*at(239, 17)
    require(upper-lower < F(1, B*B.bit_length()), "pi")
    return (lower*B//1)/F(B)


PI = machin()


def logarithm(x):
    def near(t):
        y = (t-1)/(t+1)
        require(0 <= y <= F(1,3), "log series")
        return 2*sum(y**j / j for j in range(1, 171, 2))
    v, k = F(x), 0
    while v >= 2:
        k += 1
        v /= 2
    require(k <= 10, "log scaling")
    approximation = near(v) + k*near(F(2))
    return F(approximation*B//1, B)


def phases(n):
    # Evaluate 2-2cos(2 pi j/n) by integer Horner with 256 guard bits.
    scale = 2**256 * B
    coeff = [(-1)**k * scale//factorial(2*k) for k in range(65)]
    values = []
    for j in range(n//2+1):
        x2 = scale*(2*PI*j/n)**2//1
        y = 0
        for c in reversed(coeff):
            y = c + x2*y//scale
        a = (2*scale-2*y)//2**256
        if j == 0:
            require(a == 0, "zero phase")
        else:
            require(B//4097 < a < 5*B, "nonzero phase bounds")
        values.append(a)
    require(all(a < b for a,b in zip(values,values[1:])), 'distinct phases')
    return values


def totals(n):
    vals = phases(n)
    weights = [1 if i==0 or 2*i==n else 2 for i in range(len(vals))]
    pairs = [(a,b,a+b,a*a+b*b,a*b,(1 if a==b else 2)*weights[i]*weights[j],j)
             for i,a in enumerate(vals) for j,b in enumerate(vals) if j>=i]
    tq, tk, count = 0, 0, 0
    b2, b4, b56, b120 = 2*B, 4*B, 56*B, 120*B
    sq = B*B
    for a,b,u,r2,ab,mult,j in pairs:
        for h in range(j, len(vals)):
            c = vals[h]
            weight = mult*weights[h]*(1 if a==c else 3)
            if b==c and a!=b:
                weight //= 2
            count += weight
            r = u+c
            if r == 0:
                continue
            x, y, z = r2+c*c, ab+c*u, ab*c
            l, t = r+b4, r+b2
            d = r*l
            d2, ts = d*d, t*t
            q = (((3*r-b56)*r+144*sq)*l*d2
                 - t*(6*l*x+(b120-48*r)*r*B)*l*d
                 + (2*ts+4*sq)*(-6*(r*y-3*z)+24*(r-b4)*r*B)*d
                 + 48*t*(ts+6*sq)*((16*sq-4*r*B)*y+y*y+(12*B-2*r)*z))
            k = ((-5*r-t)*d2 + 3*t*(8*r*B+x)*l*l - 24*(4*r*B-x)*t*sq)
            den = 9*d2*isqrt(d)
            tq += weight*((q*B)//(den*d))
            tk += weight*((k*B)//den)
    require(count==n**3, "all momenta counted")
    return F(tq,n**3*B), F(tk,n**3*B)+F(1,2)


def outward(pair, places=14):
    scale=10**places
    a,b=pair
    def fmt(x):
        return ("-" if x<0 else "") + str(abs(x)//scale)+"."+str(abs(x)%scale).zfill(places)
    return "("+fmt(a*scale//1)+", "+fmt(-((-b*scale)//1))+")"


def literature():
    # This comparison treats the displayed numbers as decimal inputs.
    n = 256
    gg = (sum(F(1,j) for j in range(1,n+1))-logarithm(n)-F(1,2*n)
          +F(1,12*n*n)-F(1,120*n**4))
    gamma = (gg-F(2,B),gg+F(1,252*n**6)+F(2,B))
    k1 = F("2.135730074078457")
    lms = tuple(F(1,16)-k1/(2*PI)+11*(logarithm(4*PI)-g)/(24*PI**2)
                for g in reversed(gamma))
    lms = (lms[0]-F(1,10**15), lms[1]+F(1,10**15))
    vals = tuple(4*(F("0.0075714590")-2*F("0.021810429")-c)
                 for c in reversed(lms))
    print("comparison, MS coupling shift",outward(lms))
    print("comparison, corrected printed inputs",outward(vals))
    return vals


def run():
    d = 2*len(NODES)-1
    c = [prod(F(n*n,n*n-m*m) for m in NODES if m!=n) for n in NODES]
    require(d==45 and len(set(NODES))==len(NODES), "stencil")
    for j in range(len(NODES)):
        require(sum(w/n**(2*j) for w,n in zip(c,NODES))==int(j==0), "moment")
    analytic = 10**11*factorial(d)*sum(abs(w)*F(20,9*n)**d for w,n in zip(c,NODES))
    rounding = sum(map(abs,c))*F(10**30,B)
    err = analytic+rounding
    require(err < F(4,10**13), "certified error")
    print("per-component radius below 4e-13",flush=True)
    q, k = F(0), F(0)
    for w,n in zip(c,NODES):
        qn,kn=totals(n)
        z=logarithm(n)/(PI**2)
        q += w*(qn-5*z/3)
        k += w*(kn-z)
        if n==256:
            print("L=256 unrenormalized",float(qn),float(kn),flush=True)
    g=q+2*k
    print("c_Q",outward((q-err,q+err)))
    print("A_K",outward((k-err,k+err)))
    print("c_Q+2 A_K",outward((g-3*err,g+3*err)))
    require(F("-0.551352501973") < q-err < q+err < F("-0.551352501970"),"c_Q")
    require(F("0.576936098658") < k-err < k+err < F("0.576936098661"),"A_K")
    require(F("0.602519695346") < g-3*err < g+3*err < F("0.602519695350"),"combined")
    lo,hi=literature()
    diff=(lo-g-3*err,hi-g+3*err)
    print("comparison minus actual",outward(diff))
    require(F("5.64e-9") < diff[0] < diff[1] < F("5.66e-9"), "comparison")


if __name__=="__main__":
    run()
