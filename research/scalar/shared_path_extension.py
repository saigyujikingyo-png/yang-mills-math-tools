"""Exact substitution of the positive remainder in the enlarged path dictionaries."""

from fractions import Fraction as F
import json

from .ir_shared_path import half_pair
from .shared_path_remainder_witness import FOLDER, load
from .temporal_tree_plaquette import temporal_mean_lower
from .ward_overlap_attack.shared_dictionary import RADIUS, selected_steps
from .ward_overlap_attack.shared_joint import conditions, load_native


CONTACT = (-4, -4, -3, -2, -1, 4, 1, -4, 2, 3, 4, -1, 4, 1)
JOINT_CONTACTS = ((-4, -4, -3, 4, 4, 3), (-4, -3, -2, 3, 4, 2),
                  (-4, -3, -2, 3, 2, 4, -3, -4, -2, 4, 2, 3))


def evaluate(row, values):
    return sum((F(c)*values[i] for i, c in row if i in values), F())


def thermal_moment(weight, x, k):
    return weight*(x**(k-2)+x**(10-k))


def word_table(base, thermal, shared):
    return base['word_table']+thermal['additional_word_table']+shared['new_word_table_after_base_and_thermal']


def archived_values(words, face):
    witness = face['two_level_witness']
    weight = F(witness['thermal_pair_weight_exact'])
    return {tuple(words[i]): weight*F(c) for i, c in witness['word_values_before_single_scale']}


def check_point(base, thermal, gram, shared, words, values, weight, x):
    assert all(evaluate(equation['entries'], values) == 0
               for source in (base['raw_rows'], shared['additional_original_rows']) for equation in source)
    assert all(evaluate(row, values) == 0 for _, row in shared['mirrors'])
    for name, row, rhs in shared['all_positive_rows']:
        assert evaluate(row, values) >= F(rhs), name
    for k, row in thermal['W_rows']:
        assert evaluate(row, values) == thermal_moment(weight, x, k)
    observed = {name: evaluate(row, values) for name, row in shared['readouts'].items()}
    assert observed['W1'] == thermal_moment(weight, x, 1)
    assert observed['L'] == observed['R'] > 0
    assert observed['S'] == observed['D'] == observed['N'] == 0
    physical = {tuple(words[i]): v for i, v in values.items()}
    for block in gram['failing_paths']:
        left, right = tuple(block['left_path']), tuple(block['right_path'])
        axis = block['axis']
        a = physical.get(half_pair(left, left, axis), 0)
        b = physical.get(half_pair(left, right, axis), 0)
        d = physical.get(half_pair(right, right, axis), 0)
        assert a >= 0 and d >= 0 and a*d >= b*b
    for i, steps in shared['selected_native_edge_step_indices']:
        if i in values:
            assert abs(values[i]) <= RADIUS**len(steps)
    for orbit in shared['physical_adjacent_orbit_caps']:
        first, second = orbit['word_ids']
        assert abs(values.get(first, 0)+values.get(second, 0)) <= 2*RADIUS**orbit['edge_count']
    return observed


def single_channel(base, thermal, gram, shared, face):
    words = word_table(base, thermal, shared)
    values = archived_values(words, face)
    witness = face['two_level_witness']
    weight, x = F(witness['thermal_pair_weight_exact']), F(witness['X'])
    old_count = len(base['word_table'])+len(thermal['additional_word_table'])
    new = shared['new_word_table_after_base_and_thermal']
    contact = old_count+new.index(list(CONTACT))
    empty = old_count+new.index([])
    assert [] not in base['word_table'] and not values.get(CONTACT)
    assert list(CONTACT) not in face['additional_zero_words']
    assert all(all(i != contact for i, _ in r['entries']) for r in shared['additional_original_rows'])
    ids = {tuple(words[i]): i for i, _ in witness['word_values_before_single_scale']}
    original = {ids[word]: v for word, v in values.items()}
    maximum = {ids[word]: RADIUS**len(selected_steps(word)) for word in values}
    active = {i for i, _ in shared['selected_native_edge_step_indices']}
    bad = [i for i, v in original.items() if abs(v) > maximum[i]]
    assert len(bad) == 8 and not active.intersection(bad)
    best_scale = min(maximum[i]/abs(v) for i, v in original.items())
    assert best_scale == RADIUS
    w1_row = shared['readouts']['W1']
    contact_coefficient = F(dict(w1_row)[contact])
    cases = []
    for factor in (F(1), best_scale):
        p = {i: factor*v for i, v in original.items()} | {empty: F(1)}
        before = evaluate(w1_row, p)
        p[contact] = (thermal_moment(factor*weight, x, 1)-before)/contact_coefficient
        obs = check_point(base, thermal, gram, shared, words, p, factor*weight, x)
        assert obs['L'] == factor*F(face['L_minus_S'])
        if factor == best_scale:
            assert all(abs(v) <= RADIUS**len(selected_steps(tuple(words[i]))) for i,v in p.items())
        cases.append({'scale': '1' if factor == 1 else 'A', 'contact': float(p[contact]),
                      'W1': float(obs['W1']), 'R': float(obs['R'])})
    return {'channel': face['channel'], 'contact_id': contact, 'contact_coefficient': str(contact_coefficient),
            'extra_equations': len(shared['additional_original_rows']), 'positive_rows': len(shared['all_positive_rows']),
            'old_inactive_words_exceeding_full_native_boxes': bad, 'extensions': cases}


def next_separators(report, physical, words):
    separated = []
    nonzero = []
    for cut in report['cuts']:
        left, right, axis = tuple(cut['left']), tuple(cut['right']), cut['axis']
        off_word = half_pair(left, right, axis)
        assert off_word == tuple(words[cut['id']])
        off = physical.get(off_word, 0)
        if off:
            nonzero.append(cut['id'])
        right_value = physical.get(half_pair(right, right, axis), 0)
        assert right_value == 0
        # A missing diagonal can be filled by any value at most one.
        t = F(cut['t'])
        margin = t*t-2*t*off+right_value
        if margin < 0:
            separated.append(cut['id'])
    grouped = []
    coefficients = {item['id']: F(item['coefficient']) for item in report['cuts']}
    for group in report['groups']:
        diagonal = physical.get(tuple(group['diagonal']), 0)
        value = sum(coefficients[i]*physical.get(tuple(words[i]), 0) for i in group['target_ids'])
        t, cap = F(group['adaptive_ruler']), F(group['norm_upper'])
        margin = diagonal-2*t*value+t*t*cap
        grouped.append({'diagonal': group['diagonal_id'], 'off': float(value),
                        'separates': margin < 0, 'upper': float(margin)})
    return {'nonzero_off_diagonals': nonzero, 'individual_separators': separated, 'grouped_separators': grouped}


def joint(sources, maps, raw, raw_origin, grams, faces):
    cuts, mirrors, outputs, radii, additional, _ = conditions(sources, maps)
    cert = load('shared_joint_certificate.json.gz')
    assert (len(raw), len(mirrors)) == (105704, 8) and len(cuts) >= 2071
    assert cert['raw_row_provenance'] == [list(row) for row in raw_origin]
    assert cert['summary']['all_distinct_raw_equations'] == len(raw)
    assert cert['summary']['all_positive_rows'] == len(cuts)
    assert [[k, sorted((i,F(c)) for i,c in row), F(h)] for k,row,h in cert['new_coupled_rows']] == [
        [k, sorted(row.items()), h] for k,row,h in additional]
    tables = {ch: word_table(*source) for ch, source in sources.items()}
    x = F(1,16)
    a_m, a_e = [F(faces[ch]['two_level_witness']['thermal_pair_weight_exact']) for ch in ('M','E')]
    assert a_m == 9*a_e
    assert maps['M'][100832] == maps['E'][177071] == 177071
    assert maps['M'][269000] == maps['E'][460029] == 460029
    old = archived_values(tables['M'], faces['M'])
    collision = tuple(tables['M'][1])
    assert collision == tuple(tables['E'][3]) and old[collision] and not archived_values(tables['E'], faces['E']).get(collision)
    local = {ch: {tuple(w): i for i,w in enumerate(table) if tuple(w) in old or tuple(w) in JOINT_CONTACTS or not w}
             for ch,table in tables.items()}
    for ch, source in sources.items():
        _, _, s = source
        ids = [local[ch][w] for w in JOINT_CONTACTS]
        for equation in s['additional_original_rows']:
            co = dict(equation['entries'])
            assert co.get(ids[0],0) == 0 and co.get(ids[1],0)+co.get(ids[2],0) == 0
    reports = dict(zip(('M','E'), json.loads((FOLDER/'shared_path_next_cuts.json').read_text()), strict=True))
    results = []
    for factor in (F(1), RADIUS):
        m = thermal_moment(factor*a_m,x,1)-F(1,4)
        e = thermal_moment(factor*a_e,x,1)-F(1,12)
        u, v = (m+3*e)/2, (3*e-m)/4
        physical = {word: factor*val for word,val in old.items()} | {():F(1)}
        physical.update(zip(JOINT_CONTACTS, (u,v,v), strict=True))
        assert len(physical) == 70 and all(physical.values())
        joint_values = {maps['M'][i]:physical[word] for word,i in local['M'].items()}
        assert len(joint_values) == len(physical)
        for ch, lookup in local.items():
            assert all(joint_values[maps[ch][i]] == physical[word] for word,i in lookup.items())
        for row in raw:
            assert evaluate(row.items(), joint_values) == 0
        for projection in cert['joint_projection']:
            assert evaluate(projection['row'], joint_values) == 0
        for _,row in mirrors:
            assert evaluate(row.items(), joint_values) == 0
        for name,row,rhs in cuts:
            assert evaluate(row.items(), joint_values) >= rhs, name
        assert all(abs(v) <= radii[i] for i,v in joint_values.items() if i in radii)
        if factor == RADIUS:
            assert all(abs(v) <= RADIUS**len(selected_steps(word)) for word,v in physical.items())
        result = {'scale': '1' if factor == 1 else 'A', 'nonzero_nonempty_words': len(physical)-1,
                  'joint_positive_rows': len(cuts),
                  'contact_u_v': [float(u),float(v)], 'signed_W1_slacks': {}}
        # The homogeneous right-diagonal face is excluded by the separate Wilson tree bound.
        assert temporal_mean_lower(F("2.299188"),64)>F(17,200)
        for diagonal in (177071,460029):
            assert joint_values.get(diagonal,0)-F(289,40000) == -F(289,40000)
        result['physical_tree_diagonal_slack'] = '-289/40000'
        for name,row,rhs in additional:
            if name.startswith('signed_adjacent_cap_'):
                result['signed_W1_slacks'][name.removeprefix('signed_adjacent_cap_')] = float(evaluate(row.items(),joint_values)-rhs)
        assert {'mixed', 'shear', 'mixed-shear', 'mixed+shear'} <= result['signed_W1_slacks'].keys()
        for ch, weight in (('M',a_m),('E',a_e)):
            b,t,s = sources[ch]
            values = {i:physical[word] for word,i in local[ch].items()}
            obs = check_point(b,t,grams[ch],s,tables[ch],values,factor*weight,x)
            assert obs['L'] == factor*F(faces[ch]['L_minus_S'])
            assert all(evaluate(outputs[ch+k].items(),joint_values) == v for k,v in obs.items())
            result[ch] = {'L':float(obs['L']), 'W1':float(obs['W1']),
                          **next_separators(reports[ch],physical,tables[ch])}
        assert len(result['M']['individual_separators']) == len(reports['M']['cuts']) == 6
        assert all(q['separates'] for q in result['M']['grouped_separators'])
        assert not result['E']['nonzero_off_diagonals'] and not result['E']['individual_separators']
        assert all(not q['separates'] for q in result['E']['grouped_separators'])
        results.append(result)
    return results


def main():
    sources, maps, _, raw, raw_origin, _ = load_native()
    grams = dict(zip(('M','E'), load('path_gram_certificate.json.gz'), strict=True))
    faces = dict(zip(('M','E'), json.loads((FOLDER/'shared_path_remainder_witness.json').read_text()), strict=True))
    for ch in ('M','E'):
        b,t,s = sources[ch]
        print(json.dumps(single_channel(b,t,grams[ch],s,faces[ch]), ensure_ascii=False), flush=True)
    print(json.dumps(joint(sources,maps,raw,raw_origin,grams,faces), indent=2), flush=True)


if __name__ == '__main__':
    main()
