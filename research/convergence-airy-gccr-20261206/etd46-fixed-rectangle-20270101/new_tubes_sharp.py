"""Append below new_tubes.py, or place next to it. Exact U2a solver."""
if "f0_interval" not in globals():
    from new_tubes import F, check, f0_interval


def sharp_envelope(s, beta, cells=64, depth=36):
    check(isinstance(s,(int,F)) and isinstance(beta,(int,F)), "exact inputs")
    check(0 <= s <= 4 and beta >= 0 and type(cells) is int and cells >= 1, "domain")
    lower, upper = F(1), F(1)
    for i in range(cells):
        x, y = F(i,cells), F(i+1,cells)
        near = max(F(0),s-2*y,2*x-s)
        num_lower = f0_interval((beta*near)**2,depth)[0]
        den_lower, den_upper = f0_interval(beta*beta*(s*s+4-4*s*x),depth)
        num_upper = f0_interval((beta*(s-2*x))**2,depth)[1]
        lower = min(lower, num_lower/den_upper)
        upper = min(upper, num_upper/den_lower)
    return 2*lower/(1+lower), 2*upper/(1+upper)


if __name__ == "__main__":
    for s in (0,2,4):
        beta = F(2299188,1000000)
        a,b = sharp_envelope(s,beta,16,24)
        l,h = sharp_envelope(s,beta,128,24)
        check(a <= l <= h <= b, "refining")
        print("U2a: s =",s,"beta = 2.299188 | gap x10000 in",
              l*10000//1, "to", -(-h*10000//1))
