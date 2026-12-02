"""Exact controls and the signed Gram row for physical boundary responses."""
import argparse
from collections import Counter
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path


def rational(value):
    if isinstance(value, float):
        raise ValueError("encode measurements as rational strings or integers")
    return F(value)


def positive_semidefinite(matrix):
    """Exact Schur complements, including a zero pivot."""
    a = [row[:] for row in matrix]
    while a:
        pivot = a[0][0]
        if pivot < 0 or (pivot == 0 and any(a[0][1:])):
            return False
        a = [[a[i][j] - (a[i][0]*a[0][j]/pivot if pivot else 0)
              for j in range(1,len(a))] for i in range(1,len(a))]
    return True


def gram_row(mixed, cost):
    mixed = [list(map(rational,row)) for row in mixed]
    cost = [list(map(rational,row)) for row in cost]
    count = len(mixed)
    d = (count-1)//2
    if count != 2*d+1 or d < 1 or d%2 == 0 or len(cost) != count:
        raise ValueError("use 2d+1 time shifts with positive odd d")
    if any(len(row) != count for row in mixed+cost):
        raise ValueError("mixed and cost must be square with matching dimensions")
    if any(cost[i][j] != cost[j][i] for i in range(count) for j in range(i)):
        raise ValueError("cost must be symmetric")
    if not positive_semidefinite(cost):
        raise ValueError("cost is not positive semidefinite")
    g = [[mixed[i][j]+mixed[j][i]-cost[i][j] for j in range(count)] for i in range(count)]
    diag = sum((1 if i in (0,count-1) else 2)*g[i][i] for i in range(count))
    m = (d-1)//2
    cross = [g[i][i+d]-g[i+m][i+m+1] for i in range(d+1)]
    extra = sum(map(abs,cross))
    return {"odd_d":d,"diagonal":diag,"signed_cross":cross,"added":extra,"row":diag+extra}


def polynomial_refresh(field_bound, partition_upper, chebyshev_degree):
    """Uniform original SU(2) density error; only rational upper and lower bounds."""
    if chebyshev_degree < 1 or chebyshev_degree & (chebyshev_degree-1):
        raise ValueError("the certificate uses a power of two for Chebyshev doubling")
    degree = 120
    top = 2*field_bound
    exp_tail = F(top**(degree+1),factorial(degree+1))/(1-F(top,degree+2))
    assert 0 < top < degree+2
    # Integral exp(H.u) over normalized Haar on the unit three-sphere.
    term = F(1)
    partition = term
    for j in range(1,51):
        term *= F(field_bound**2,4*j*(j+1))
        partition += term
    ratio = F(field_bound**2,4*51*52)
    partition += term*ratio/(1-ratio)
    assert (1+exp_tail)*partition < partition_upper
    # Round the doubling recurrence down on a fixed rational mesh.
    grid = 10**30
    value = (F(partition_upper+1,partition_upper-1)*grid).__floor__()
    for _ in range(chebyshev_degree.bit_length()-1):
        value = 2*value**2//grid-grid
    assert value > grid
    step = exp_tail+F(grid,value)**2
    moves = 153*(64+128)
    field_error = 2*moves*step
    gain_error = 64*32*moves*step
    scale = 10**18
    def upper(x):
        return F(-(-x*scale).__floor__(),scale)
    return {"field_bound":field_bound,"Taylor_degree":degree,"partition_range":[1,partition_upper],
            "reciprocal_Chebyshev_degree":chebyshev_degree,"single_link_error":upper(step),
            "moves":moves,"one_shear_trial_uniform_error":upper(field_error),
            "sum_64_gain_uniform_error":upper(gain_error),"sum_64_decimal":float(gain_error)}


def central_diagonal():
    """Check the SOS and the many-to-one comparison for varying positive forms."""
    checks = 0
    p = [F(1,4),F(2,3),F(7,8)]
    a = [(1-x*x)/(1+x*x) for x in p]
    b = max(p)
    for d in (1,2,3,4,7,9):
        B = b**(4*d)
        for s in (F(0),F(1,4),F(15,16),F(1)):
            polynomial = (1+s)*sum(s**j for j in range(2*d))-4*d*s**d
            squares = (1-s**d)**2+2*sum(s**j*(1-s**(d-j))**2 for j in range(1,d))
            assert polynomial == squares >= 0
        for n in (0,1,4,9):
            z = [sign*x**(4*d*n) for sign,x in zip((1,-2,3),p)]
            norm = sum(zj*zj for zj in z)
            moment = sum(zj*zj*x**(4*d) for zj,x in zip(z,p))
            xi = 1-moment/(B*norm)
            total = weighted_proxy = proxy = 0
            for i in range(2*d+1):
                w = 1 if i in (0,2*d) else 2
                test = (1,(-1)**i,(-1)**(i//2))
                cost = sum(ai*uj*uj for ai,uj in zip(a,test))
                def evaluate(shift):
                    response = sum(ai*uj*zj*x**shift for ai,uj,zj,x in zip(a,test,z,p))
                    return response**2/cost
                total += w*evaluate(i)
                center = w*evaluate(d)
                proxy += center
                weighted_proxy += b**(2*(i-d))*center
            error = xi*norm
            for k in range(1,d+1):
                for x in p:
                    t = x/b
                    paired = (x**(d-k)-b**(-k)*x**d)**2+(x**(d+k)-b**k*x**d)**2
                    assert paired == x**(2*(d-k))*(1-t**k)**2*(1+b**(4*k)*t**(2*k))
                    assert paired <= x**(2*(d-k))*(1-t**(4*d))**2
            assert b**(2*d)*proxy <= weighted_proxy <= proxy/b**(2*d)
            assert total <= norm-moment and proxy <= norm-moment
            residual = total+weighted_proxy-error
            assert residual <= 0 or residual**2 <= 4*total*weighted_proxy
            checks += 1
    return {"rational_operator_examples":checks,"scalar_SOS_examples":24,
            "central_microstep_coefficient":"4d","comparison_squared_error_factor":"1"}


def controls():
    tetra = [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    for period in (4,6,8,12):
        counts = Counter(tuple((a-b)%period for a,b in zip(x,y)) for x in tetra for y in tetra)
        assert len(counts) == 13 and counts[(0,0,0)] == 4 and sum(counts.values()) == 16

    # Positive transfer with a gapless, very light tail and finite fifth inverse moment.
    eps, xfast = F(1,10**9), F(1,32)
    eta = F(184528125,111889600832)
    lower_c1 = (1-eps)*xfast
    upper_c6 = (1-eps)*2*xfast**6 + eps
    slow_upper = upper_c6/(64*eta*lower_c1)
    assert slow_upper < F(1,64) and F(2)**5/64 == F(1,2)

    # A two-energy admissible V. The trial r_i is deliberately imperfect.
    d = 3
    x,y = F(1,2),F(3,4)
    phi = [(x**i+y**i)/4 for i in range(2*d+1)]
    trial = [value+F((-1)**i,97) for i,value in enumerate(phi)]
    A = [(1-p*p)/(1+p*p) for p in (x,y)]
    assert sum(1/z for z in A)/16 <= 1
    mixed = [[r*v for v in phi] for r in trial]
    cost = [[r*s for s in trial] for r in trial]
    answer = gram_row(mixed,cost)
    loss = 2-x**(4*d)-y**(4*d)
    assert 0 < answer["added"] and answer["row"] <= loss

    # Clipping the negative eigenvalue of G would exceed the true V on coordinate 2.
    # The positive eigenvector of this G has nonzero second coordinate.
    assert not positive_semidefinite([[F(0),F(-1)],[F(-1),F(-1)]])
    assert positive_semidefinite([[F(1),F(1)],[F(1),F(1)]])
    return {"tetra_displacements":len(counts),"reflected_error_coefficient":16,
            "gapless_circle_W1_lower":lower_c1,"gapless_circle_W6_upper":upper_c6,
            "gapless_slow_window_upper":slow_upper,
            "gapless_slow_window_decimal":float(slow_upper),
            "tail_fifth_inverse_upper":63*eps,"physical_row_example":answer,
            "physical_example_actual_loss":loss,"central_diagonal":central_diagonal(),
            "uniform_link_polynomials":[polynomial_refresh(14,32768,2048),
                                        polynomial_refresh(16,131072,4096)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path,
                        help="JSON matrices mixed and cost on the same conditional background")
    args = parser.parse_args()
    if args.input is None:
        output = controls()
    else:
        data = json.loads(args.input.read_text())
        output = gram_row(data["mixed"], data["cost"])
    print(json.dumps(output, indent=2, default=str))
