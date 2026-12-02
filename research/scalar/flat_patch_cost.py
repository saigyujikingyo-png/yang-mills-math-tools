"""Finite checks for the wall-fixed Wilson patch and its Ising comparison."""

from fractions import Fraction
from itertools import combinations, product
from math import atan2, cos, dist, isclose, pi, sin, sqrt
from random import Random

from scalar.column_pair import ONE, conjugate, multiply
from scalar.strong_layers import edges_of_face


def neighbor(site, axis):
    adjacent = list(site)
    adjacent[axis] += 1
    return tuple(adjacent)


def unit_quaternion(rng):
    components = [rng.gauss(0, 1) for _ in range(4)]
    norm = sqrt(sum(x*x for x in components))
    return tuple(x / norm for x in components)


def noise_rotation(rng, angle):
    axis = [rng.gauss(0, 1) for _ in range(3)]
    norm = sqrt(sum(x*x for x in axis))
    return (cos(angle), *(sin(angle) * x / norm for x in axis))


def quaternion_power(quaternion, exponent):
    sine = sqrt(sum(x*x for x in quaternion[1:]))
    if sine == 0:
        if quaternion[0] < 0:
            raise ValueError("the principal logarithm reaches its cut point")
        return ONE
    angle = exponent * atan2(sine, quaternion[0])
    return (cos(angle), *(sin(angle) * x / sine for x in quaternion[1:]))


def nonabelian_box(side, seed, rough=False):
    """Compare the explicit flat representative with the full Wilson action."""
    rng = Random(seed)
    sites = list(product(range(side + 1), repeat=3))
    inside = {p for p in sites if all(0 < coordinate < side for coordinate in p)}
    frame = {p: unit_quaternion(rng) if p in inside else ONE for p in sites}
    links = {}
    moving = set()
    angle = 0.6 if rough else 1 / (100 * side**2.5)
    for site in sites:
        for axis in range(3):
            if site[axis] == side:
                continue
            other = neighbor(site, axis)
            edge = site, axis
            if site in inside or other in inside:
                links[edge] = multiply(
                    multiply(conjugate(frame[site]), noise_rotation(rng, angle)),
                    frame[other],
                )
                moving.add(edge)
            else:
                links[edge] = ONE
    assert len(moving) == 3 * side * (side - 1)**2
    assert len(links) - len(moving) == 12 * side**2
    if rough:
        middle = side // 2
        prefix = ONE
        for x in range(side - 1):
            prefix = multiply(prefix, links[((x, middle, middle), 0)])
        links[((side - 1, middle, middle), 0)] = multiply(conjugate(prefix), (-1, 0, 0, 0))

    magnetic = 0.0
    mixed_faces = 0
    for site in sites:
        for plane in combinations(range(3), 2):
            if any(site[axis] == side for axis in plane):
                continue
            # All vertices of the face are inside this open box, without wrap.
            edges = edges_of_face(site, plane, side + 1)
            bottom, left, right, top = (links[edge] for edge in edges)
            holonomy = multiply(multiply(bottom, right),
                                multiply(conjugate(top), conjugate(left)))
            magnetic += 0.5 * dist(holonomy, ONE)**2
            mixed_faces += 0 < sum(e in moving for e in edges) < 4
    assert 0 < mixed_faces <= 48 * side**2
    assert magnetic > 0
    if not rough:
        assert magnetic < 1 / (8 * side**2)

    grounded = {}
    max_holonomy = 0.0
    pivot = (0.5, 0.5, 0.5, 0.5) if rough else ONE
    pivot_inverse = conjugate(pivot)
    for y, z in product(range(side + 1), repeat=2):
        row = [ONE]
        for x in range(side):
            row.append(multiply(row[-1], links[((x, y, z), 0)]))
        holonomy = row[-1]
        max_holonomy = max(max_holonomy, dist(holonomy, ONE))
        for x, transport in enumerate(row):
            fraction = x / side
            from_pivot = quaternion_power(multiply(pivot_inverse, conjugate(holonomy)), fraction)
            remove_reference = quaternion_power(pivot_inverse, -fraction)
            correction = multiply(multiply(pivot, from_pivot),
                                  multiply(remove_reference, pivot_inverse))
            grounded[(x, y, z)] = multiply(correction, transport)
    assert max_holonomy <= sqrt(2 * side**2 * magnetic) + 1e-12
    if rough:
        assert isclose(max_holonomy, 2, abs_tol=1e-12)
    wall_error = max(dist(grounded[p], ONE) for p in sites if p not in inside)
    assert wall_error < 1e-12

    kinetic = 0.0
    for (site, axis), link in links.items():
        transformed = multiply(multiply(grounded[site], link),
                               conjugate(grounded[neighbor(site, axis)]))
        kinetic += 0.5 * dist(transformed, ONE)**2
    assert (kinetic + magnetic / 2) / magnetic <= 200 * side**2
    return magnetic, wall_error, kinetic / magnetic, mixed_faces


def first_mode(side, amplitude=1e-3):
    values = {(y, z): amplitude * sin(pi*y/side) * sin(pi*z/side)
              for y, z in product(range(side + 1), repeat=2)}
    # 2 sin²(angle/2) remains accurate for the small-angle limit.
    def deficit(angle):
        return 2 * sin(angle / 2)**2

    magnetic = 0.0
    for site, theta in values.items():
        for axis in range(2):
            if site[axis] < side:
                delta = theta - values[neighbor(site, axis)]
                magnetic += side * deficit(delta / side)
    lower = sum(deficit(theta) for theta in values.values()) / side / magnetic
    upper = side * sum(deficit(theta / side) for theta in values.values()) / magnetic
    exact_limit = 1 / (8 * sin(pi / (2 * side))**2)
    assert lower <= upper + 1e-14
    assert isclose(lower, exact_limit, rel_tol=2e-7)
    assert isclose(upper, exact_limit, rel_tol=2e-7)
    return lower, upper, exact_limit


def ising_cross_ratio():
    states = list(product((-1, 1), repeat=3))
    # Integer log_2 weights include unequal row and column factors.
    log_kernel = [[x[0]*x[1] + 2*x[2] + sum(a*b for a, b in zip(x, y))
                   - 3*y[0]*y[1] + y[2] for y in states] for x in states]
    diameter = 0
    for first, second in product(log_kernel, repeat=2):
        ratios = [a-b for a, b in zip(first, second)]
        diameter = max(diameter, max(ratios) - min(ratios))
    assert diameter == 12
    return 2**diameter


def minplus_product(left, right):
    count = len(right)
    return [[min(row[k] + right[k][j] for k in range(count))
             for j in range(count)] for row in left]


def projected_action_example():
    """Verify every endpoint for a finite Bellman problem with one flat orbit."""
    states = list(product(range(7), (0, 1)))
    count = len(states)
    potential = [2 * radius**2 for radius, _ in states]
    step = [[16 * ((r - s)**2 + 11 * (left != right)) + r*r + s*s
             for s, right in states] for r, left in states]
    zeros = (0, 1)
    f = [min(row[z] for z in zeros) for row in step]

    def advance(vector):
        return [min(cost + tail for cost, tail in zip(row, vector)) for row in step]

    # After at most count edges a shortest path to the zero orbit is simple.
    for _ in range(count):
        f = advance(f)
    assert advance(f) == f
    bound = 9
    assert all(min(row[z] for z in zeros) <= bound * w
               for row, w in zip(step, potential))
    retention = Fraction(17, 18)
    free = [0] * count
    paths = [[0 if i == j else float("inf") for j in range(count)]
             for i in range(count)]
    max_errors = []
    for half_length in range(1, 6):
        free = advance(free)
        assert all(cost >= (1 - retention**half_length) * exact
                   for cost, exact in zip(free, f))
        for _ in range(2):
            paths = minplus_product(paths, step)
        max_error = 0
        for x, y in product(range(count), repeat=2):
            # The group swaps the two consecutive states at each fixed radius.
            actual = min(paths[x][y], paths[x][y ^ 1])
            limit = f[x] + f[y]
            assert (1 - retention**half_length) * limit <= actual
            assert actual <= (1 + (2*bound - 1) * retention**(half_length - 1)) * limit
            max_error = max(max_error, abs(actual - limit))
        max_errors.append(max_error)
    assert paths[0][1] == 176 and paths[0][0] == 0
    return max_errors


def time_dependent_action_example():
    """Check the true-wall recurrence, reversed endpoints and gauge projection."""
    states = list(product(range(7), (0, 1)))
    count = len(states)
    zeros = (0, 1)
    potential_shift = (1, 0, -1, 1, -1)
    kinetic_shift = (-1, 1, 1, 0)
    error = 16
    bound = 72
    retention = 1 - Fraction(1, 2 * bound)

    def potential(t, r):
        return 2 * (4*r - potential_shift[t % len(potential_shift)])**2

    def time_step(t):
        shift = kinetic_shift[t % len(kinetic_shift)]
        matrix = [[16 * (4*(r - s) - shift)**2 + 2816 * (left != right)
                   + (potential(t, r) + potential(t+1, s)) // 2
                   for s, right in states] for r, left in states]
        for i, (r, _) in enumerate(states):
            assert min(matrix[i][z] for z in zeros) <= bound * (potential(t, r) + error)
            assert min(matrix[z][i] for z in zeros) <= bound * (potential(t+1, r) + error)
        assert all(matrix[z][z] <= 2 * error for z in zeros)
        return matrix

    steps = [time_step(t) for t in range(12)]
    assert steps[0] != steps[1] and steps[0] != list(map(list, zip(*steps[0])))

    def arc(ordered_steps):
        result = ordered_steps[0]
        for next_step in ordered_steps[1:]:
            result = minplus_product(result, next_step)
        return result

    max_defects = []
    for j in range(1, 7):
        left = arc(steps[:j])
        right = arc(steps[j:2*j])
        whole = minplus_product(left, right)
        free_left = [min(row) for row in left]
        flat_left = [min(row[z] for z in zeros) for row in left]
        free_right = [min(col) for col in zip(*right)]
        flat_right = [min(col[z] for z in zeros) for col in zip(*right)]
        exact_error = error * sum(retention**(i-1) * (Fraction(1, 2) + Fraction(i, bound))
                                  for i in range(1, j+1))
        assert exact_error <= 5 * bound * error
        for free, flat in ((free_left, flat_left), (free_right, flat_right)):
            for free_cost, flat_cost in zip(free, flat):
                assert free_cost <= flat_cost
                assert free_cost >= (1 - retention**j) * flat_cost - exact_error
        worst = 0
        for x, y in product(range(count), repeat=2):
            projected = min(whole[x][y], whole[x][y ^ 1])
            reference = flat_left[x] + flat_right[y]
            assert free_left[x] + free_right[y] <= projected <= reference
            worst = max(worst, reference - projected)
        assert whole[0][1] > min(whole[0][0], whole[0][1])
        max_defects.append(worst)
    return max_defects


if __name__ == "__main__":
    for side in (2, 4, 8):
        magnetic, wall_error, ratio, faces = nonabelian_box(side, 80371 + side)
        print(f"nonabelian R={side}  W={magnetic:.7g}  wall={wall_error:.2g}"
              f"  kinetic/W={ratio:.7g}  mixed faces={faces}")
    magnetic, wall_error, ratio, _ = nonabelian_box(4, 80418, rough=True)
    print(f"central holonomy -1  R=4  W={magnetic:.7g}  wall={wall_error:.2g}"
          f"  kinetic/W={ratio:.7g}")
    for side in (2, 4, 8, 16):
        lower, upper, limit = first_mode(side)
        print(f"first mode R={side:2d}  kinetic/W in [{lower:.9g}, {upper:.9g}]"
              f"  small-amplitude limit={limit:.9g}")
    print(f"all-endpoint projected action errors, j=1..5: {projected_action_example()}")
    print(f"time-varying orbit endpoint deficits, j=1..6: {time_dependent_action_example()}")
    print(f"Ising M=3  exact cross-ratio at beta=log(2) is {ising_cross_ratio()}")
