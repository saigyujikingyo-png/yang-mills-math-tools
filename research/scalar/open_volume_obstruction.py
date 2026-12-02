"""High-precision character check of both strong-coupling coefficients on a four-edge square."""

import mpmath as mp


def square(beta,cutoff):
    kinetic=mp.diag([(mp.besseli(l+1,beta)/mp.besseli(1,beta))**4 for l in range(cutoff)])
    magnetic=mp.matrix(cutoff,cutoff)
    face=mp.matrix(cutoff,cutoff)
    bessel=[mp.besseli(l,beta/2) for l in range(2*cutoff+1)]
    for i in range(cutoff):
        for j in range(cutoff):
            magnetic[i,j]=bessel[abs(i-j)]-bessel[i+j+2]
        if i:
            face[i,i-1]=face[i-1,i]=mp.mpf(".5")
    return magnetic*kinetic*magnetic,magnetic*kinetic*mp.matrix(list(range(1,cutoff+1))),face


def coefficients(beta,r,n,cutoff):
    transfer, h, face=square(beta,cutoff)
    h=transfer**(r-1)*h
    h/=mp.norm(h)
    v=transfer**n*h
    a=mp.fdot(h,v)
    hF=face*h
    j=mp.fdot(v,v)/a**2
    k=mp.fdot(hF,transfer**n*hF)/a-(mp.fdot(hF,v)/a)**2
    vf=mp.besseli(2,beta)/mp.besseli(1,beta)
    return mp.log(j)/(4*vf**(8*r)),4*k/vf**(4*n)


def verify():
    with mp.workdps(90):
        for r,n in ((1,1),(1,2),(2,1),(2,2)):
            values=[]
            for beta in map(mp.mpf,(".3",".15",".075",".015",".0075")):
                current=coefficients(beta,r,n,12)
                values.append(current)
                if beta==mp.mpf(".0075"):
                    refined=coefficients(beta,r,n,16)
                    assert max(abs(refined[i]-current[i]) for i in (0,1))<mp.mpf("1.e-30")
            for i in (0,1):
                assert abs(values[-1][i]-1)<abs(values[0][i]-1)
                assert abs(values[-1][i]-1)<mp.mpf(".01")
            print(f"r={r}, n={n}, beta=.0075: "
                  f"log(j)/(4 v^(8r))={float(values[-1][0]):.9f}, "
                  f"4 K_n/v^(4n)={float(values[-1][1]):.9f}")


if __name__=="__main__":
    verify()
