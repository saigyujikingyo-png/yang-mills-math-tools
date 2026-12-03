from fractions import Fraction as F
z, m = F(1, 3), 18
lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(m))
hi = lo + 2*z**(2*m+1)/((2*m+1)*(1-z*z))
assert 932736 < (256*(1+4*lo))**2 < (256*(1+4*hi))**2 < 932737
assert F(5,17408)*(1+F(160,24*11))*F(3,8)**138 < F(1,10**60)
assert 5*lo + F(6,97) > F(903,256)
r = F(41**2 * 2210, 1601 * 48**2)
assert 2*(r-1)/(r+1) > F(71,10000)
