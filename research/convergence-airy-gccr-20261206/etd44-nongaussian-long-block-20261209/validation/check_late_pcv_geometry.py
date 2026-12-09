#!/usr/bin/env python3
"""Independent original-face geometry for the late PCV / WA1 splice.

This checks a new connecting argument. It does not replay the parallel
PCV author's unpublished code or test a Gibbs sampler.
"""
import itertools
import json
from pathlib import Path


def shift(x, axis, step, dims):
    y = list(x)
    y[axis] = (y[axis] + step) % dims[axis]
    return tuple(y)


def face(x, mu, nu):
    return x, min(mu, nu), max(mu, nu)


def cube_faces(x, dims):
    result = set()
    for mu, nu in itertools.combinations(range(3), 2):
        other = next(j for j in range(3) if j not in (mu, nu))
        result.add(face(x, mu, nu))
        result.add(face(shift(x, other, 1, dims), mu, nu))
    return result


def cube_vertices(x, dims):
    return {
        tuple((x[j] + bit[j]) % dims[j] for j in range(3))
        for bit in itertools.product((0, 1), repeat=3)
    }


def check(dims):
    count = 0
    for x in itertools.product(*(range(n) for n in dims)):
        for mu in range(3):
            nu, rho = [j for j in range(3) if j != mu]
            opposite = shift(shift(x, nu, -1, dims), rho, -1, dims)
            c1, c2 = cube_faces(x, dims), cube_faces(opposite, dims)
            incident = {
                face(x, mu, nu),
                face(shift(x, nu, -1, dims), mu, nu),
                face(x, mu, rho),
                face(shift(x, rho, -1, dims), mu, rho),
            }
            assert x != opposite
            assert len(c1) == len(c2) == 6
            assert not c1.intersection(c2)
            assert len(incident) == 4
            assert len(c1.intersection(incident)) == 2
            assert len(c2.intersection(incident)) == 2
            assert incident <= c1.union(c2)
            assert cube_vertices(x, dims).intersection(cube_vertices(opposite, dims)) == {
                x, shift(x, mu, 1, dims)
            }
            # The four coefficients in D_c1+D_c2 - D_incident are zero;
            # all other original-face coefficients are nonnegative.
            for p in c1.union(c2).union(incident):
                assert int(p in c1) + int(p in c2) - int(p in incident) >= 0
            count += 1
    return {"periods": list(dims), "all_original_edges_checked": count,
            "two_incident_faces_per_cube": 2, "complete_incident_face_count": 4}


if __name__ == "__main__":
    rows = [check(dims) for dims in ((4, 4, 4), (4, 6, 8), (6, 8, 10), (4, 4, 10))]
    output = {"status": "ALL_CHECKS_PASS", "checks": rows,
              "total_original_edges": sum(row["all_original_edges_checked"] for row in rows),
              "scope": "independent finite original-torus incidence check; no PCV code replay"}
    text = json.dumps(output, indent=2) + "\n"
    Path(__file__).with_name("late_pcv_geometry_results.json").write_text(text)
    print(text, end="")
