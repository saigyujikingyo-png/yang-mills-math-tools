"""Recompute decimal bounds and exact small-model identities without network access."""

import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def dec(value):
    value = F(value)
    return Decimal(value.numerator) / Decimal(value.denominator)


def bridge_numbers(values):
    z = {k: F(v) for k, v in values.items() if isinstance(v, str) and k != "underlying"}
    domain = values["contract"]
    assert domain["endpoint_domain"] == "individual_gauge_orbits_of_both_true_endpoints"
    assert domain["trace_scope"] == "physical_gauge_invariant_transfer"
    assert not domain["full_temporal_gauge_trace_upper_available"]
    ell = values["min_half_width"]
    trace = z["purity_trace_upper_at_8"] ** (2 * ell // 8)
    rh = z["unconditioned_contact_h_lower"] - 16 * z["sup_f"] * z["sup_h"] * trace
    rg = z["unconditioned_contact_g_lower"] - 16 * z["sup_f"] * z["sup_g"] * trace
    t = z["reader_coefficient"]
    pair = rh + t * rg
    cost = z["cost_h_upper"] + 2 * t * z["unconditioned_reader_cross_upper"] + t * t * z["cost_g_upper"]
    absolute = pair * pair / cost
    relative = absolute / z["source_norm_upper"]
    old_only = rh * rh / z["cost_h_upper"] / z["source_norm_upper"]
    risk = sum(F(v) for v in values["nominal_marginal_risks"].values())
    assert 0 < cost < z["cost_h_upper"] and 0 < rh < pair
    assert relative > F("0.0031372") and old_only > F("0.00200154")
    assert risk == F("0.035") < z["full_published_event_nominal_risk"]
    sharp_at_ell = 2 * (Decimal(2).sqrt() - 1)
    assert sharp_at_ell * dec(relative) > Decimal("0.0025989")
    assert relative / (ell + 1) > F("0.000032342")
    return {
        "endpoint_domain": domain["endpoint_domain"],
        "trace_scope": domain["trace_scope"],
        "half_width_minimum": ell,
        "unconditioned_reader_cost_upper": str(dec(cost)),
        "residual_contact_h_lower": str(dec(rh)),
        "residual_contact_g_lower": str(dec(rg)),
        "joint_residual_contact_lower": str(dec(pair)),
        "absolute_bridge_lower": str(dec(absolute)),
        "relative_bridge_lower": str(dec(relative)),
        "old_only_relative_bridge_lower": str(dec(old_only)),
        "joint_over_old_factor": str(dec(relative / old_only)),
        "relative_energy_lower_b1": str(dec(relative / (ell + 1))),
        "relative_energy_lower_b96": str(sharp_at_ell * dec(relative)),
        "relative_energy_lower_b192": str(dec(relative)),
        "nominal_componentwise_union": str(dec(risk)),
        "published_superset_nominal_union": str(dec(z["full_published_event_nominal_risk"])),
    }


def sewn_numbers(values, bridge):
    source = values["source_confirmation"]
    target = Decimal(values["target"])
    a = Decimal(source["vacuum_upper"])
    z_upper = 1 + Decimal("0.420") ** 36
    raw_upper = sum((Decimal(source["mean"]), Decimal(source["se"]) * Decimal(source["critical"]),
                     Decimal(source["numerical_pad"])))
    assert abs(z_upper * raw_upper - a) < Decimal("1e-19")
    historical = Decimal(source["old_independent_upper"])
    results = {"confirmation_upper_from_report_inputs": str(z_upper * raw_upper)}
    absolute_bridge = Decimal(bridge["absolute_bridge_lower"])
    results["same_absolute_bridge_renormalized"] = {
        "fresh_independent_cap": {"relative_lower": str(absolute_bridge / a), "nominal_union": "0.049"},
        "historical_independent_cap": {"relative_lower": str(absolute_bridge / historical), "nominal_union": "0.059"},
    }
    assert absolute_bridge / a > Decimal("0.0017920")
    assert absolute_bridge / historical > Decimal("0.0033920")
    for name in ("innovation41", "strip45"):
        data = {k: Decimal(v) for k, v in values[name].items()}
        residual = data["D_upper"]
        h = data["signed_h"]
        passes_source = (target - h) ** 2 / residual
        fresh = h + (a * residual).sqrt()
        old = h + (historical * residual).sqrt()
        assert abs(passes_source - data["required_source"]) < Decimal("1e-19")
        assert abs(fresh - data["U_upper"]) < Decimal("1e-18")
        assert fresh > target and old > target
        results[name] = dict(required_source_upper=str(passes_source),
                             fresh_U_upper=str(fresh), historical_U_upper=str(old),
                             fresh_source_to_required=str(a / passes_source),
                             declared_joint_risk=str(data["risk"]))
    incoming = values["innovation41"]
    far_contact = Decimal(bridge["residual_contact_g_lower"])
    positive_source_cap = ((far_contact - Decimal(incoming["signed_h"])) ** 2
                           / Decimal(incoming["D_upper"]))
    hypothetical_share = ((far_contact - target) ** 2
                          / (Decimal("0.751439") * Decimal("0.000005516")))
    assert historical > positive_source_cap > Decimal(incoming["required_source"])
    assert hypothetical_share > Decimal("0.000046748")
    results["innovation41"]["required_source_upper_for_positive_net_only"] = str(positive_source_cap)
    results["innovation41"]["hypothetical_net_share_at_static_target"] = str(hypothetical_share)
    return results


def project(paths, values, key):
    masses, sums = {}, {}
    for path, probability in paths.items():
        label = key(path)
        masses[label] = masses.get(label, F(0)) + probability
        sums[label] = sums.get(label, F(0)) + probability * values[path]
    return {path: sums[key(path)] / masses[key(path)] for path in paths}


def inner(paths, left, right):
    return sum(p * left[path] * right[path] for path, p in paths.items())


def sub(left, right):
    return {path: value - right[path] for path, value in left.items()}


def add(left, right):
    return {path: value + right[path] for path, value in left.items()}


def true_paths(kernel, states):
    assert all(sum(kernel[(x, z)] for z in states) == 1 for x in states)
    assert all(kernel[(x, z)] == kernel[(z, x)] > 0 for x in states for z in states)
    return {(x, y, z): kernel[x, y] * kernel[y, z] / len(states)
            for x, y, z in product(states, repeat=3)}


def additive_identity(paths, source, eig):
    f = {path: source(path[1]) for path in paths}
    factor = eig / (1 + eig * eig)
    prediction = {path: factor * (source(path[0]) + source(path[2])) for path in paths}
    leftover = sub(f, prediction)
    for arm in (0, 2):
        assert not any(project(paths, leftover, lambda path: path[arm]).values())
    total = inner(paths, f, f) * (1 - eig * eig) / (1 + eig * eig)
    assert inner(paths, leftover, leftover) == total
    return f, prediction, total


def overlap_examples():
    states = tuple(product((-1, 1), repeat=2))
    a, b, c = F(1, 4), F(1, 3), F(1, 2)
    kernel = {(x, z): (1 + a*x[0]*z[0] + b*x[1]*z[1] + c*x[0]*x[1]*z[0]*z[1]) / 4
              for x, z in product(states, repeat=2)}
    paths = true_paths(kernel, states)
    f, additive, total = additive_identity(paths, lambda y: y[0], a)
    raw = project(paths, f, lambda p: (p[0], p[2]))
    orbit = project(paths, f, lambda p: (p[0][0], p[2][0]))
    squared = {}
    for name, actual in (("raw", raw), ("orbit", orbit)):
        residual, mixed = sub(f, actual), sub(actual, additive)
        assert inner(paths, residual, mixed) == 0
        v, n = inner(paths, residual, residual), inner(paths, mixed, mixed)
        assert v + n == total
        squared[name] = {"bridge": str(v), "endpoint_nonadditive": str(n)}
    gap = inner(paths, sub(raw, orbit), sub(raw, orbit))
    assert 0 < gap == F(squared["orbit"]["bridge"]) - F(squared["raw"]["bridge"])
    assert gap == F(squared["raw"]["endpoint_nonadditive"]) - F(squared["orbit"]["endpoint_nonadditive"])

    p = F(1, 2)
    reset = {(x, z): p * (x == z) + (1-p)/4 for x, z in product(states, repeat=2)}
    paths = true_paths(reset, states)
    target, _, _ = additive_identity(paths, lambda y: y[0] + 2*y[1], p)
    h = {path: path[1][0] for path in paths}
    g = {path: path[1][1] - path[1][0] for path in paths}
    e = lambda path: (path[0], path[2])
    book = lambda x: sub(x, project(paths, x, e))
    ht, gt, wt = book(h), book(g), book(add(h, g))
    rh, rg = inner(paths, target, ht), inner(paths, target, gt)
    hc, gc = inner(paths, ht, ht), inner(paths, gt, gt)
    cc = inner(paths, ht, gt)
    assert rh > 0 and rg > 0 and cc < 0
    h_witness = rh**2 / hc
    both_witness = inner(paths, target, wt)**2 / inner(paths, wt, wt)
    assert both_witness > h_witness
    old_and_endpoints = lambda path: (e(path), path[1])
    assert project(paths, g, old_and_endpoints) == g
    assert project(paths, target, old_and_endpoints) == target
    return {
        "strictly_positive_reversible_gauge_example": {
            **squared, "additive_residual": str(total), "gauge_endpoint_gap": str(gap)},
        "negative_overlap_with_zero_new_innovation_example": {
            "h_response": str(rh), "g_response": str(rg), "h_cost": str(hc),
            "g_cost": str(gc), "signed_cross": str(cc), "h_witness": str(h_witness),
            "both_witness": str(both_witness), "new_innovation": "0"},
    }


def thermal_norm_example():
    eig = (F(1), F(7, 8), F(1, 32))
    m = ((0, 1, F(2, 3)), (1, 0, -2), (F(2, 3), -2, 1))
    c = {1: F(1, 256), 2: F(-44, 256), 3: F(1)}
    n = 12
    weights = list(product(range(len(eig)), repeat=2))

    def trace_at_distance(s):
        return sum(m[a][b] ** 2 * eig[a] ** (n-s) * eig[b] ** s for a, b in weights)

    signed = sum(c[i] * c[j] * trace_at_distance(i+j) for i, j in product(c, repeat=2))
    positive = sum(m[a][b]**2 * eig[a]**(n-6) *
                   sum(c[i] * eig[a]**(3-i) * eig[b]**i for i in c)**2 for a, b in weights)
    vacuum = sum(m[0][b]**2 * sum(c[i]*eig[b]**i for i in c)**2 for b in range(len(eig)))
    assert signed == positive >= vacuum > 0
    return {"signed_thermal_numerator": str(signed), "vacuum_norm_square": str(vacuum)}


def main():
    source = json.loads((ROOT / "SOURCES.json").read_text())
    manifest_ids = {row["id"] for group in ("primary", "supplement", "cross") for row in source[group]}
    contract = source["bridge_outward"]["contract"]
    assert {contract["signed_endpoint_bound_source"], contract["endpoint_gap_source"]} <= manifest_ids
    with localcontext() as ctx:
        ctx.prec = 42
        bridge = bridge_numbers(source["bridge_outward"])
        result = {
            "scope": "published decimal inputs and independent exact finite examples, no Wilson trajectory replay",
            "bridge_and_energy": bridge,
            "same_source_norm_gate": sewn_numbers(source["residual_exact_published_decimals"], bridge),
            "exact_examples": overlap_examples(),
            "thermal_spectral_square_example": thermal_norm_example(),
        }
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
