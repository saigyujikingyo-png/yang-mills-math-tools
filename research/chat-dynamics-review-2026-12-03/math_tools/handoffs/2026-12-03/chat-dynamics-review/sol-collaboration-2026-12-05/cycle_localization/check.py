import itertools
import json
from collections import Counter, defaultdict, deque
from fractions import Fraction
from pathlib import Path


ONE = (1, 0, 0, 0)
I = (0, 1, 0, 0)
J = (0, 0, 1, 0)
K = (0, 0, 0, 1)


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(value):
    a, b, c, d = value
    return (a, -b, -c, -d)


def negate(value):
    return tuple(-component for component in value)


def rotate(value, gauge):
    return multiply(multiply(gauge, value), conjugate(gauge))


Q8 = (ONE, I, J, K, negate(ONE), negate(I), negate(J), negate(K))


def square_chain(square_count):
    edges = []
    cycles = []
    bridges = []
    for index in range(square_count):
        start = 4 * index
        cycles.append(set(range(len(edges), len(edges) + 4)))
        edges.extend((start + local, start + (local + 1) % 4) for local in range(4))
        if index:
            bridges.append(len(edges))
            edges.append((start - 3, start))
    return edges, cycles, bridges


def two_core(edges, opened):
    adjacent = defaultdict(set)
    for edge in opened:
        tail, head = edges[edge]
        adjacent[tail].add(edge)
        adjacent[head].add(edge)
    remaining = set(opened)
    queue = deque(node for node, incident in adjacent.items() if len(incident) == 1)
    while queue:
        node = queue.popleft()
        if len(adjacent[node]) != 1:
            continue
        edge = adjacent[node].pop()
        remaining.remove(edge)
        tail, head = edges[edge]
        neighbor = head if tail == node else tail
        adjacent[neighbor].remove(edge)
        if len(adjacent[neighbor]) == 1:
            queue.append(neighbor)
    return remaining


def fundamental_loop_labels(edges, opened, labels):
    adjacent = defaultdict(list)
    for edge in sorted(opened):
        tail, head = edges[edge]
        adjacent[tail].append((head, edge, labels[edge]))
        adjacent[head].append((tail, edge, conjugate(labels[edge])))
    gauges = {}
    component = {}
    tree = set()
    for root in sorted(adjacent):
        if root in gauges:
            continue
        gauges[root] = ONE
        component[root] = root
        queue = deque([root])
        while queue:
            node = queue.popleft()
            for neighbor, edge, label in adjacent[node]:
                if neighbor in gauges:
                    continue
                tree.add(edge)
                gauges[neighbor] = multiply(gauges[node], label)
                component[neighbor] = root
                queue.append(neighbor)

    loops = defaultdict(list)
    for edge in sorted(opened - tree):
        tail, head = edges[edge]
        carried = multiply(multiply(gauges[tail], labels[edge]), conjugate(gauges[head]))
        loops[component[tail]].append(carried)
    return loops


def equivalent_under_q8(edges, opened, first, second):
    first_loops = fundamental_loop_labels(edges, opened, first)
    second_loops = fundamental_loop_labels(edges, opened, second)
    assert first_loops.keys() == second_loops.keys()
    return all(
        any(
            all(rotate(a, gauge) == b for a, b in zip(first_loops[root], second_loops[root]))
            for gauge in Q8
        )
        for root in first_loops
    )


def reveal_weight(pattern_counts, edge_count, reveal_probability):
    return sum(
        count * reveal_probability**size * (1 - reveal_probability)**(edge_count - size)
        for size, count in pattern_counts.items()
    )


def enumerate_control(square_count, bridge_changes):
    edges, cycles, bridges = square_chain(square_count)
    edge_count = len(edges)
    first = [ONE] * edge_count
    second = first.copy()
    if bridge_changes:
        assert square_count == 2
        changed = bridges[0]
        first[min(cycles[0])] = I
        first[min(cycles[1])] = I
        second = first.copy()
        second[changed] = J
        necessary_open = set.union(*cycles, {changed})
        trace_before = multiply(I, I)[0]
        trace_after = multiply(I, rotate(I, J))[0]
        assert (trace_before, trace_after) == (-1, 1)
    else:
        changed = min(cycles[0])
        second[changed] = negate(ONE)
        necessary_open = cycles[0]

    mismatch = Counter()
    for number_open in range(edge_count + 1):
        for indices in itertools.combinations(range(edge_count), number_open):
            opened = set(indices)
            distinguishes = necessary_open <= opened
            assert (changed in two_core(edges, opened)) == distinguishes
            q8_equivalent = equivalent_under_q8(edges, opened, first, second)
            assert q8_equivalent == (not distinguishes)
            if distinguishes:
                # The changed central loop label or the barbell word trace certifies
                # inequivalence under SU(2), including gauges outside Q8.
                mismatch[number_open] += 1

    reveal_probability = Fraction(1, 5)
    exact_probability = reveal_weight(mismatch, edge_count, reveal_probability)
    assert exact_probability == reveal_probability**len(necessary_open)
    return {
        "squares": square_count,
        "edges": edge_count,
        "changed_bridge": bridge_changes,
        "patterns_checked": 2**edge_count,
        "distinguishing_patterns_by_open_count": dict(mismatch),
        "exact_probability_at_p_one_fifth": str(exact_probability),
        "required_open_edges": len(necessary_open),
    }


def verify_moment_and_transfer():
    for precision in (Fraction(0), Fraction(1, 16), Fraction(1, 2), Fraction(2)):
        signal_squared = 4 * precision
        second_scalar = Fraction(1)
        second_norm = Fraction(1)
        for _ in range(4):
            second_scalar = signal_squared * second_scalar + second_norm
            second_norm *= signal_squared + 4
        variance = second_scalar - signal_squared**4
        assert variance == ((signal_squared + 4)**4 - signal_squared**4) / 4

    rows = []
    for scale in (4, 8, 16, 32, 64):
        precision = Fraction(1, scale)
        square_count = scale**6
        eigenvalue = 1 - Fraction(1, scale**2)
        flip = (1 - eigenvalue) / 2
        assert 1 - 2 * flip == eigenvalue
        risk = ((1 + precision)**4 - precision**4) / (square_count * precision**4)
        assert risk == Fraction((scale + 1)**4 - 1, scale**6)
        rows.append({
            "precision": str(precision),
            "squares": square_count,
            "transfer_eigenvalue": str(eigenvalue),
            "risk_bound_with_exact_radii": str(flip + risk),
            "risk_bound_with_exact_radii_decimal": float(flip + risk),
        })
    return rows


def main():
    result = {
        "square_and_spectator_controls": [enumerate_control(n, False) for n in (1, 2, 3)],
        "nonabelian_bridge_control": enumerate_control(2, True),
        "fixed_mass_redundancy_controls": verify_moment_and_transfer(),
        "sampling": "None. Reveal weights and moment recurrences use exact rational arithmetic.",
    }
    path = Path(__file__).with_name("CHECKS.json")
    path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
