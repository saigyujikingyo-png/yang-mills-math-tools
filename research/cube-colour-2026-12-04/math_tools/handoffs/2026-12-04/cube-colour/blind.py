"""Extend the existing rational rank-two plane table to the new eight audited margins."""
import json
from pathlib import Path
from sympy import Matrix, Rational as Q

HERE = Path(__file__).resolve().parent


def positive(matrix):
    return all(matrix[:j, :j].det() > 0 for j in range(1, matrix.rows+1))


def check(rows):
    prior = json.loads((HERE.parent/"local42/prior-six.json").read_text())["previous_six"]
    c = Matrix([Q(1,256), -Q(11,64), 1])
    v = Matrix([-2,0,1,0])
    old = Matrix([[Q(x) for x in row] for row in prior["response_matrix"]])
    r = old[:2, :]
    for i, j in ((2356015,101689),(297347,20160)):
        a, b = Q(i,10**9), Q(j,10**9)
        r = r.col_join(Matrix([[a,b,-c[0]*a-c[1]*b]]))
    w = Matrix([[167029,5507,194470,151],[5507,309926,5546,-1076],
                [194470,5546,244469,185],[151,-1076,185,225170]])/10**6
    h = w[:,3]*w[3,:]/w[3,3]
    d = Matrix([[226,12,5],[12,15,0],[5,0,8]])/10**6
    assert r.rank() == 2 and r*c == Matrix.zeros(4,1)
    assert positive(w) and positive(d-r.T*w.inv()*r)
    assert positive((w-h)[:3,:3]) and (w-h)[3,:] == Matrix.zeros(1,4)
    norm, mirror = (v.T*w*v)[0], (v.T*h*v)[0]
    point_norm = Q(79,1000)
    assert point_norm > norm/36
    values = dict(R1=(v.T*r)[0], Rstar=(v.T*r*c)[0], D1=d[0,0],
                  Dstar=(c.T*d*c)[0], planeW=norm, planeH=mirror,
                  pointW=point_norm, pointH=mirror/36)
    slack = min(min(x-Q(rows[k]["lo"]), Q(rows[k]["hi"])-x) for k,x in values.items())
    assert slack > 0 and values["Dstar"] > 0
    return dict(rank=int(r.rank()), weak_response=str(values["Rstar"]),
                weak_norm=str(values["Dstar"]), minimum_slack=float(slack),
                point_noise=str(point_norm-norm/36))


if __name__ == "__main__":
    from measure import cube_rows
    print(check(cube_rows()["rows"]))
