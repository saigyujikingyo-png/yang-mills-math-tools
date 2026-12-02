"""Oriented Wilson boundary forces and the symmetric thermal energy window."""

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import combinations
from math import cosh, factorial
from pathlib import Path

import numpy as np
from scipy.special import ive

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from local_word_slab import DATA, SOURCE, TASKS, name, read_sources
from wilson_exchange_parity import (AXIS, BETA, INVERSE, SHAPE, incident_staples,
                                    moments_from_fields, multiply)


def exact_window():
    """Two-sided finite-transfer test, including the diagonal thermal weight."""
    f = Fraction
    spectrum = [f(1), f(3, 4), f(2, 5)]
    den = response = window = central = f(0)
    for i, x in enumerate(spectrum):
        for j, y in enumerate(spectrum):
            z = y / x
            w = f(1 + i + 2*j, 7)**2 * x**10 * y**2
            den += w * (1 + z*z)
            response += w * (1-z)**2
            central += 2*w*z
            if f(2, 3) <= z <= f(3, 2):
                window += w*(1+z*z)
    assert den-response == central
    assert 0 < window < (den-response)*(f(3, 2)+f(2, 3))/2 < den
    return {"mass_in_window": str(window/den),
            "upper_at_log_3_over_2": str(central/den*(f(3, 2)+f(2, 3))/2)}


def bessel_series(order, r):
    """Bracket sum x^k/(k!(k+order)!) using positive rational terms."""
    x = r*r/4
    term = total = Fraction(1,factorial(order))
    degree = 28
    for k in range(1,degree+1):
        term *= x/(k*(k+order))
        total += term
    first = term*x/((degree+1)*(degree+order+1))
    ratio = x/((degree+2)*(degree+order+2))
    assert ratio < 1
    return total, total+first/(1-ratio)


def certified_force_saving(beta, claimed):
    step = Fraction(1,32)
    high = 6*beta
    node_minimum = Fraction(1,4)
    for k in range(1,int(high/step)+1):
        r = k*step
        i1_low, i1_high = bessel_series(1,r)
        i2_low, i2_high = bessel_series(2,r)
        # A(r)=I_2/I_1 and A'=1-A^2-3A/r in dimension four.
        a_low = r*i2_low/(2*i1_high)
        a_high = r*i2_high/(2*i1_low)
        node_minimum = min(node_minimum, a_low/r, 1-a_high*a_high-3*a_high/r)
    uniform_covariance = (1-2*step)*node_minimum
    assert uniform_covariance > claimed
    exact_saving = 12*beta*beta*claimed/(4+high)
    return dict(beta=float(beta), covariance_lower=str(claimed),
                four_link_saving_lower_rational=str(exact_saving),
                four_link_saving_lower=float(exact_saving))


def at(field, steps):
    return np.roll(field, -steps, axis=0)


def dot(left, right):
    return np.einsum('...i,...i->...', left, right)


def directional_staples(u, i):
    edge, time = u[..., i, :], u[..., 0, :]
    across = np.roll(time, -1, axis=AXIS[i])
    plus = multiply(multiply(time, at(edge, 1)), across * INVERSE)
    minus = at(multiply(multiply(time * INVERSE, edge), across), -1)
    total = incident_staples(u, i)
    norms = np.linalg.norm(total, axis=-1)
    h = BETA * norms
    scale = np.divide(ive(2, h), norms*ive(1, h), out=np.zeros_like(h), where=h > 0)
    return total, plus, minus, total * scale[..., None]


def check_force_derivative(u, i, j, normals, face, full, odd):
    """Differentiate distinct original action faces at one site without staples."""
    site = (0,1,4,7)
    def move(x, direction, n=1):
        axis = AXIS[direction]
        dest = list(x)
        dest[axis] = (dest[axis]+n) % SHAPE[axis]
        return tuple(dest)

    edges = [(site,i),(move(site,i),j),(move(site,j),i),(site,j)]
    faces = set()
    for x,d in edges:
        for other in range(4):
            if other != d:
                for origin in (x,move(x,other,-1)):
                    faces.add((origin,min(d,other),max(d,other)))

    def action(eps):
        changes = {}
        for (x,d), normal in zip(edges,normals):
            link = u[(*x,d)]
            tangent = normal[site]-face[site]*link
            speed = np.linalg.norm(tangent)
            changes[x,d] = np.cos(eps*speed)*link + eps*np.sinc(eps*speed/np.pi)*tangent
        def link(x,d):
            return changes.get((x,d),u[(*x,d)])
        total = electric_difference = 0.
        for x,d,e in faces:
            term = BETA*dot(multiply(link(x,d),link(move(x,d),e)),
                            multiply(link(x,e),link(move(x,e),d)))
            total += term
            if d == 0:
                assert x[0] in (0,SHAPE[0]-1)
                electric_difference += term if x[0] == 0 else -term
        return np.array([total,electric_difference])

    step = 1e-5
    derivatives = (action(step)-action(-step))/(2*step)
    np.testing.assert_allclose(derivatives,[12*face[site]-full[site],odd[site]],rtol=0,atol=4e-8)


def derivatives(u, st, i, j, check):
    a, d = u[..., i, :], u[..., j, :]
    b = np.roll(d, -1, axis=AXIS[i])
    c = np.roll(a, -1, axis=AXIS[j])
    ab, dc = multiply(a, b), multiply(d, c)
    face = dot(ab, dc)
    normals = [multiply(dc, b*INVERSE), multiply(a*INVERSE, dc),
               multiply(d*INVERSE, ab), multiply(ab, c*INVERSE)]
    geometry = [(i, None), (j, i), (i, j), (j, None)]
    full = 12*face
    odd = np.zeros_like(face)
    local_fields, single_means = [], []
    for n, edge, (direction, shift) in zip(normals, (a,b,c,d), geometry):
        total, plus, minus, link_mean = (st[direction] if shift is None else
            [np.roll(value, -1, axis=AXIS[shift]) for value in st[direction]])
        tang = n - face[..., None]*edge
        if check:
            np.testing.assert_allclose(dot(n,edge), face, rtol=0, atol=2e-15)
            np.testing.assert_allclose(dot(tang,tang), 1-face**2, rtol=0, atol=4e-15)
        full -= BETA*dot(tang, total)
        odd += BETA*dot(tang, plus-minus)
        local_fields.append(total-n)
        single_means.append(dot(n,link_mean))
    if check:
        check_force_derivative(u,i,j,normals,face,full,odd)
    mean4, _ = moments_from_fields(local_fields)
    # Simultaneously integrate one edge in each of two temporally distinct faces.
    # Opposite spatial directions ensure that the two edges share no action face.
    mean_i, mean_j = [(single_means[k]+single_means[k+2])/2 for k in (0,1)]
    return face, full, odd, mean4, mean_i, mean_j


def response_wall(g, plus, minus):
    return np.mean(g*(plus+minus))/2


def response_force(full, odd, plus, minus):
    return np.mean((full+odd)*plus+(full-odd)*minus)/2


def measure(task):
    key = name(*task)
    u = np.fromfile(SOURCE/(key+'.f32'), dtype='<f4').astype(float).reshape(SHAPE)
    norms = np.linalg.norm(u, axis=-1, keepdims=True)
    if np.max(abs(norms-1)) > 2e-6:
        raise ValueError(f'nonunit original link in {key}')
    u /= norms
    st = {i: directional_staples(u, i) for i in (1, 2, 3)}
    rows = []
    with np.load(DATA/(key+'.npz')) as src, np.load(DATA/(key+'_reflected.npz')) as ref:
        z_slab = at((src['means'][1, :, :, -1]-ref['means'][:, :, -1]).mean(axis=1), 1)
    for i,j in combinations(st, 2):
        g, full, odd, mean4, mean_i, mean_j = derivatives(u, st, i, j, task == (0,16))
        g_pair = g-at(g,3)
        full_pair, odd_pair = full-at(full,3), odd+at(odd,3)
        plus = at(g,1)-at(g,2)
        minus = at(g,-1)-at(g,-2)
        splus = at(mean4,1)-at(mean4,2)
        sminus = at(mean4,-1)-at(mean4,-2)
        offset_mean = mean4-.6
        c_loop = 0.
        for left, right in [(mean_i,mean_j),(mean_j,mean_i)]:
            c_loop += response_wall(left-at(left,3), at(right,1)-at(right,2),
                                    at(right,-1)-at(right,-2))/2
        row = dict(wall_norm=np.mean(g_pair*g_pair),
                   wall_force_contact=8*np.mean(1-g*g),
                   wall_force_observed=np.mean(g_pair*full_pair),
                   pair_full_norm=np.mean(full_pair*full_pair),
                   pair_odd_norm=np.mean(odd_pair*odd_pair),
                   wall_response=c_loop,
                   force_response_raw=response_force(full_pair,odd_pair,plus,minus),
                   force_response_odd=np.mean(odd_pair*(plus-minus))/2,
                   force_response_integrated=response_force(full_pair,odd_pair,splus,sminus),
                   mean_offset=np.mean(offset_mean),
                   four_edge_product2=np.mean(offset_mean*at(offset_mean,2)),
                   four_edge_product3=np.mean(offset_mean*at(offset_mean,3)),
                   full_score_null=response_wall(full_pair,plus,minus))
        rows.append(row)
        if (i,j) == (1,2):
            patch = (slice(None),slice(None),slice(None,-1),0)
            slab_result = response_force(full_pair[patch],odd_pair[patch],z_slab,-at(z_slab,3))
            slab_wall = response_wall(g_pair[patch],z_slab,-at(z_slab,3))
    result = {key: float(np.mean([row[key] for row in rows])) for key in rows[0]}
    result.update(force_response_slab=slab_result, wall_response_slab=slab_wall)
    return result


def main():
    sha = read_sources()
    midpoint = json.loads((DATA/'midpoint.json').read_text())
    b_index = midpoint['names'].index('C2_width2')
    u_index = midpoint['names'].index('midpoint')
    with ThreadPoolExecutor(max_workers=4) as pool:
        data = dict(zip(TASKS, pool.map(measure, TASKS)))
    pairs = []
    for k, first in enumerate((0,2,4,6)):
        items = [data[c,d] for c in (first,first+1) for d in (16,48)]
        row = {key: np.mean([item[key] for item in items]) for key in items[0]}
        row['two_placement_norm'] = 2*midpoint['four_pairs'][k][b_index][-1]
        row['full_response_norm'] = midpoint['four_pairs'][k][u_index][-1]
        # Distinct time layers at distance two or three contain no common action
        # face between the two integrated sets. Subtract the product of means
        # from independent chains, with the same constant shift in every product.
        means = [np.mean([data[c,d]['mean_offset'] for d in (16,48)]) for c in (first,first+1)]
        row['two_placement_norm_four_edges'] = 2*(row['four_edge_product2']-np.prod(means))
        row['full_response_norm_four_edges'] = 2*(row['four_edge_product2']-row['four_edge_product3'])
        row['two_placement_difference'] = row['two_placement_norm_four_edges']-row['two_placement_norm']
        for ingredient in ('mean_offset','four_edge_product2','four_edge_product3'):
            del row[ingredient]
        row['boundary_force_norm'] = row['pair_full_norm']-row['pair_odd_norm']
        row['contact_residual'] = row['wall_force_observed']-row['wall_force_contact']
        pairs.append(row)
    estimates = {key: [float(np.mean(v)),float(np.std(v,ddof=1)/2)] for key in pairs[0]
                 for v in [[row[key] for row in pairs]]}
    mean = {key: v[0] for key,v in estimates.items()}
    k, c, b = (mean[key] for key in ('wall_norm','wall_response','two_placement_norm'))
    norm = mean['boundary_force_norm']
    cross = mean['wall_force_contact']
    residual_norm = norm-cross*cross/k
    gains = {}
    for key in ('force_response_odd','force_response_integrated','force_response_slab'):
        v = mean[key]
        gains[key] = (v-cross*c/k)**2/residual_norm
    assert residual_norm > 0 and np.isfinite(list(gains.values())).all()
    # Fixed coefficient forms are linear in thermal moments, so their pair-level
    # spreads do not require inverting an estimated Gram or taking a ratio.
    def fixed_projection(row, coeff):
        u,v = coeff
        return (2*u*row['wall_response']+2*v*row['force_response_odd']
                -u*u*row['wall_norm']-2*u*v*row['wall_force_contact']-v*v*row['boundary_force_norm'])

    combined = [fixed_projection(p,(1/14,-1/600)) for p in pairs]
    wall_only = [fixed_projection(p,(1/32,0)) for p in pairs]
    def report_group(values):
        return [float(np.mean(values)),float(np.std(values,ddof=1)/2)]

    linear = dict(rounded_combined=report_group(combined),
                  rounded_combined_minus_wall=report_group(np.subtract(combined,wall_only)),
                  rounded_combined_minus_three_quarters_B=report_group(
                      np.subtract(combined,[.75*p['two_placement_norm'] for p in pairs])),
                  rounded_combined_minus_three_quarters_B_four_edges=report_group(
                      np.subtract(combined,[.75*p['two_placement_norm_four_edges'] for p in pairs])))
    combined_q = c*c/k+gains['force_response_odd']
    b_four = mean['two_placement_norm_four_edges']
    plugin = dict(wall_projected_sq=c*c/k, wall_over_two_norm=c*c/(k*b),
                  upper_window_at_half=(1-c*c/(k*b))*cosh(.5),
                  denominator_fraction=norm/mean['pair_full_norm'],
                  force_residual_norm=residual_norm, additional_projection_sq=gains,
                  combined_projected_sq=combined_q, combined_over_two_norm=combined_q/b,
                  combined_upper_window_at_half=(1-combined_q/b)*cosh(.5),
                  four_edge_wall_over_two_norm=c*c/(k*b_four),
                  four_edge_combined_over_two_norm=combined_q/b_four,
                  four_edge_wall_window_at_half=(1-c*c/(k*b_four))*cosh(.5),
                  four_edge_combined_window_at_half=(1-combined_q/b_four)*cosh(.5))
    certificates = [certified_force_saving(Fraction('2.299188'),Fraction(7,1000)),
                    certified_force_saving(Fraction('2.510363'),Fraction(59,10000))]
    print(json.dumps(dict(sha256=sha, exact=exact_window(), mean_and_pair_se=estimates,
                          certified_force_savings=certificates,plug_in=plugin,linear_comparisons=linear),
                     indent=2))


if __name__ == '__main__':
    main()
