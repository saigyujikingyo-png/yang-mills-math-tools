"""Train and hold out a bounded test of the four-slice magnetic Hellinger affinity."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t

DATA = Path(__file__).resolve().with_name('mixed_paired_reflected_anchors_data')
HADAMARD = np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]])/2
LOG_GRID = np.arange(-8, 9)*np.log(4)/8
THRESHOLD = math.cos(math.sqrt(1-.94636))


def array(directory):
    fields = []
    hashes = {}
    for s in range(2):
        chains = []
        for j in range(12):
            filename = directory/f's{s}_c{j:02d}.csv.gz'
            hashes[filename.name] = hashlib.sha256(filename.read_bytes()).hexdigest()
            with gzip.open(filename, 'rt') as file:
                assert file.readline().strip() == 'draw,copy0_t1,copy0_t4,copy1_t1,copy1_t4'
                values = np.loadtxt(file, delimiter=',')
            assert values.shape == (192, 5) and np.array_equal(values[:, 0], np.arange(192))
            assert np.isfinite(values).all() and abs(values[:, 1:]).max() <= 1
            chains.append(values[:, 1:])
        fields.append(chains)
    return np.array(fields), hashes


def train(z):
    assert z.shape == (2, 4, 192, 4)  # prevents use of a held-out chain
    mu = np.zeros((2, 4))
    mu[:, 0] = z[:, :, :, 0].mean(axis=(1, 2))
    raw_var = ((z-mu[:, None, None, :])**2).mean(axis=(1, 2))
    var = .75*raw_var+.25*raw_var[::-1]
    assert np.min(var) > 0
    return mu, var


def labels(z, mu, var):
    # z can contain either geometry. Neither stratum nor chain is available to r.
    a = ((z-mu[0])**2/var[0]+np.log(var[0])).sum(axis=-1)
    b = ((z-mu[1])**2/var[1]+np.log(var[1])).sum(axis=-1)
    ell = np.clip((a-b)/4, -np.log(4), np.log(4))
    return np.clip(np.floor(ell*8/np.log(4)+8.5).astype(int), 0, 16)


def marginal(values):
    n, count = values.shape
    assert count == 192
    m = values.mean(axis=1)
    se = m.std(ddof=1)/np.sqrt(n)
    blocks = values.reshape(n, 4, -1).mean(axis=2)
    bs = blocks.std(ddof=1)/np.sqrt(4*n)
    return {'mean': float(m.mean()), 'se_chains': float(se), 'se_48_blocks': float(bs),
            'working_se': float(max(se, bs)), 'df': n-1, 'chain_means': m.tolist()}


def test(values, bins, idx):
    report = [marginal(values[s, idx]) for s in (0, 1)]
    estimate = sum(x['mean'] for x in report)/2
    components = np.array([x['working_se']/2 for x in report])
    se = np.linalg.norm(components)
    df = (se**4/sum(w**4/x['df'] for w, x in zip(components, report)))
    margin = sum(t.ppf(.975, x['df'])*x['working_se']/2 for x in report)
    return {'U': float(estimate), 'upper_simultaneous_95_unclamped': float(estimate+margin),
            'affinity_upper_simultaneous_95': float(min(1, estimate+margin)),
            'upper_welch_95_unclamped': float(estimate+t.ppf(.95, df)*se),
            'U_welch_two_sided_95': [float(estimate-t.ppf(.975, df)*se),
                                     float(estimate+t.ppf(.975, df)*se)],
            'welch_se': float(se), 'welch_df': float(df),
            'margin_below_threshold': float(THRESHOLD-min(1, estimate+margin)),
            'two_marginals': report,
            'histograms': [np.bincount(bins[s, idx].ravel(), minlength=17).tolist() for s in (0, 1)]}


def paired_halves(a):
    d = a[:, 96:].mean(axis=1)-a[:, :96].mean(axis=1)
    return {'difference': float(d.mean()), 'se': float(d.std(ddof=1)/np.sqrt(len(d)))}


def two_groups(a, b):
    x, y = a.mean(axis=1), b.mean(axis=1)
    se = math.sqrt(x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y))
    return {'mean_a': float(x.mean()), 'mean_b': float(y.mean()),
            'a_minus_b': float(x.mean()-y.mean()), 'se': float(se)}


def independent_bounded_chains(result):
    # Supplement added after unblinding. No independence between times is used.
    group = result['two_marginals']
    obs = (np.array([v for g in group for v in g['chain_means']])-.25)/3.75
    n, x = len(obs), obs.mean()
    assert 0 < x < 1 and np.all((0 <= obs) & (obs < 1))
    log_product = np.log1p(-obs).sum()
    product_upper = -math.expm1((math.log(.05)+log_product)/n)
    def divergence(q):
        return x*math.log(x/q)+(1-x)*math.log((1-x)/(1-q))

    kl_upper = brentq(lambda q: divergence(q)+math.log(.05)/n, x, 1-1e-12)
    target = (THRESHOLD-.25)/3.75
    return {'independent_whole_chains': n, 'protocol_U_product_95': .25+3.75*product_upper,
            'protocol_U_KL_95': .25+3.75*kl_upper,
            'product_p_at_threshold': math.exp(n*math.log1p(-target)-log_product),
            'KL_p_at_threshold': math.exp(-n*divergence(target))}


def checks(values, magnetic):
    summaries = []
    for s in (0, 1):
        fields = {}
        for name, a in [('variational', values[s, 4:]), ('mean_magnetic', magnetic[s, 4:])]:
            fields[name] = {'even_cold_minus_odd_hot': two_groups(a[::2], a[1::2]),
                            'longer_warm_B_minus_A': two_groups(a[4:], a[:4]),
                            'second_minus_first': paired_halves(a),
                            'individual_halves': [paired_halves(a[:4]), paired_halves(a[4:])]}
        summaries.append(fields)
    return summaries


def main(directory):
    y, hashes = array(directory)
    z = y @ HADAMARD.T
    mu, var = train(z[:, :4])
    bins = labels(z, mu, var)
    values = np.exp(LOG_GRID[bins])
    values[1] = 1/values[1]
    results = {name: test(values, bins, idx) for name, idx in
               [('holdout_A', slice(4, 8)), ('holdout_B', slice(8, 12)), ('combined', slice(4, 12))]}
    m = y.mean(axis=3)
    report = {'threshold': THRESHOLD, 'log_r_table': LOG_GRID.tolist(),
              'r_table': np.exp(LOG_GRID).tolist(), 'training_means': mu.tolist(),
              'training_covariance_diagonal': var.tolist(), 'results': results,
              'heldout_magnetic_each_geometry': [marginal(m[s, 4:]) for s in (0, 1)],
              'diagnostics_by_geometry': checks(values, m), 'data_sha256': hashes,
              'post_unblinding_bounded_chain_checks':
                  {name: independent_bounded_chains(point) for name, point in results.items()}}
    out = directory/'analysis.json'
    out.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    for name, point in results.items():
        print(name, 'U', point['U'], 'SE', point['welch_se'],
              'upper 95', point['affinity_upper_simultaneous_95'])
    print('threshold', THRESHOLD)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--directory', type=Path, default=DATA)
    main(parser.parse_args().directory)
