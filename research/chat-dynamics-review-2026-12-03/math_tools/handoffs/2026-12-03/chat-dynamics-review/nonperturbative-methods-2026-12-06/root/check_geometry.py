"""Actual periodic spatial-plaquette incidence for the all-plane anchor extension.

Exact integer geometry; no Wilson simulation and no probability-proof certification.
"""
from collections import defaultdict
from itertools import product
import json


def run(L):
    verts = list(product(*(range(n) for n in L)))
    def move(v, d, s=1):
        w = list(v)
        w[d] = (w[d]+s) % L[d]
        return tuple(w)
    def edge(v, d, s=1):
        return (v, d) if s == 1 else (move(v, d, -1), d)
    planar = list(product(range(L[0]), range(L[1])))
    colors = {}
    for v in planar:
        conflicts = {colors[w] for w in colors if all(
            min(abs(v[d]-w[d]), L[d]-abs(v[d]-w[d])) <= 3 for d in range(2))}
        colors[v] = next(c for c in range(49) if c not in conflicts)
    zcolor = {z: (2 if L[2] % 2 and z == L[2]-1 else z % 2) for z in range(L[2])}
    assert all(zcolor[z] != zcolor[(z+1) % L[2]] for z in range(L[2]))
    all_edges, private, labels = {}, {}, {}
    for v in verts:
        patterns = ((1, 2, -1, -2), (-1, -2, 1, 2))
        loops = []
        for steps in patterns:
            w, es = v, []
            for step in steps:
                d, s = abs(step)-1, 1 if step > 0 else -1
                es.append(edge(w, d, s))
                w = move(w, d, s)
            assert w == v
            loops.append(es)
        all_edges[v] = set(loops[0]+loops[1])
        private[v] = {loops[0][2], loops[1][2]}
        assert len(private[v]) == 2
        labels[v] = (colors[v[:2]], zcolor[v[2]])
    # Every actual spatial plaquette has at most one released edge of any color.
    released = defaultdict(dict)
    for v in verts:
        for e in private[v]:
            assert e not in released[labels[v]]
            released[labels[v]][e] = v
    plaquettes = []
    for v in verts:
        for d, f in ((0, 1), (0, 2), (1, 2)):
            plaquettes.append({(v, d), (move(v, d), f), (move(v, f), d), (v, f)})
    incidence = 0
    for color, records in released.items():
        for p in plaquettes:
            assert len(p.intersection(records)) <= 1
            incidence += 1
        for v in verts:
            if labels[v] == color:
                assert all(records[e] == v for e in all_edges[v] if e in records)
    # Temporal faces through the fixed slice contain only one spatial link on that slice;
    # no temporal link is released. Thus the same property holds for those faces.
    assert max(colors.values()) < 49
    return {"periods": L, "sites": len(verts), "actual_colors": len(released),
            "color_plaquette_incidence_checks": incidence,
            "loop_ownership_checks": len(verts)}


if __name__ == "__main__":
    results = [run(L) for L in ((4, 4, 4), (4, 5, 5), (5, 6, 6), (8, 8, 5), (8, 10, 8))]
    print(json.dumps({"status": "PASS", "geometries": results,
                     "scope": "Integer periodic incidence, color bounds and no private-edge cross-read."}, indent=2))
