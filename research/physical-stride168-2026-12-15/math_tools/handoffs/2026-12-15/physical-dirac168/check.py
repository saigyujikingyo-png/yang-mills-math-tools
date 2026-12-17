"""Run finite Wilson diagnostics from chain summaries, or rebuild with --full."""
from argparse import ArgumentParser
from math import sqrt
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from interval_flow import certificate
from probe import (HERE, BETAS, CHAINS, SAMPLES, coef_text, evaluate, fit,
                   read_moments)


def audit():
    core = HERE.parents[3]/'VerifiedCore'
    lean = (core/'lean-toolchain').read_text().strip()
    paths = sorted((core/'.lake'/'packages').glob('*/.lake/build/lib/lean'))
    if not paths:
        raise RuntimeError('Requires an existing local Mathlib cache')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths)))
    subprocess.run(['elan', 'run', lean, 'lean', '-j2', '-DwarningAsError=true', 'Audit.lean'],
                   cwd=HERE, env=env, check=True)
    print('Lean finite identities passed')


def replay(full, jobs):
    with TemporaryDirectory(prefix='dirac168-') as tmp:
        root = Path(tmp)
        def build(name):
            subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra', '-Werror',
                            '-ffp-contract=off', '-fopenmp', name+'.cpp', '-o', root/name],
                           cwd=HERE, check=True)
        def run(name, **options):
            subprocess.run(['./'+name], cwd=root, check=True, **options,
                           env=dict(os.environ, OMP_NUM_THREADS=str(jobs)))
        build('selftest')
        run('selftest')
        if not full:
            return
        for name in ('sample', 'moments', 'ledger'):
            build(name)
        run('sample')
        with (root/'moments.csv').open('wb') as out:
            run('moments', stdout=out)
        fresh = read_moments(root/'moments.csv')
        with (root/'ledger.csv').open('wb') as out:
            run('ledger', input=coef_text(fresh).encode(), stdout=out)
        for ref, out in [('moments.csv.gz', 'moments.csv'), ('ledger.csv', 'ledger.csv')]:
            a = np.loadtxt(HERE/ref, delimiter=',')
            b = np.loadtxt(root/out, delimiter=',')
            assert np.allclose(a, b, rtol=1e-10, atol=1e-10)
            print('fresh', out, 'max_abs_diff', f'{abs(a-b).max():.4g}')


def measurements(group, ledger, L, model, ids):
    # Both ledgers, including paired differences, use the same held-out chains.
    a = evaluate(group, L, model, ids)
    line = ledger[ids-CHAINS//2].mean(0)
    control_variance = line[4]-line[3]**2
    ritz, control = np.split(line[5:], 2)
    def counters(raw, variance):
        terms = raw[:5]/variance
        vsum = terms.sum()
        target, strong, norm, moment, residual = raw[5:]/variance
        return np.r_[terms, vsum, target, strong, vsum-target, vsum-strong,
                     abs(terms).sum()/abs(vsum), vsum/target,
                     terms[0]+terms[1], np.sqrt(residual/norm), moment/norm]
    return a, counters(ritz, a[1]), counters(control, control_variance)


def summarize():
    data = read_moments(HERE/'moments.csv.gz')
    ledger = np.loadtxt(HERE/'ledger.csv', delimiter=',')
    assert np.isfinite(ledger).all() and ledger.shape == (2*CHAINS, 25)
    assert (ledger[:, :3] == [[i%4, i//4+CHAINS//2, SAMPLES] for i in range(2*CHAINS)]).all()
    assert (ledger[:, -1] < 1e-22).all()
    print('MC 16 chains per box, 8 train + 8 held out, 128 samples per chain')
    print('test means +/- delete-chain jackknife SE conditional on fitted c,g')
    print('validation columns P var D lo hi qlo qhi IBP err_H0g mean_shift gf')
    print('ledger columns A1a A1b A2 A3 A4 sum RHS strong sum-RHS sum-strong '
          'l1/abs(sum) sum/RHS A1 relative_grad_error M59')
    test = np.arange(CHAINS//2, CHAINS)
    for box, group in enumerate(data):
        L, beta = 6+2*(box//2), BETAS[box%2]
        model = fit(group, L)
        mins = model[-1]*L**2
        assert mins[0] > 2 and mins[-1] < 1e4
        print(f'L={L} beta={beta:.6f} train q={model[4][0]:.5f} '
              f'L2*H0 Ritz range [{mins[0]:.5f},{mins[-1]:.5f}]')
        def score(ids):
            return measurements(group, ledger[box::4], L, model, ids)
        scores = score(test)
        leave = [score(np.delete(test, i)) for i in range(len(test))]
        for k, label in enumerate(['test', 'Ritz58', 'control58']):
            vals = scores[k]
            se = np.std([a[k] for a in leave], axis=0)*sqrt(len(test)-1)
            assert np.isfinite(vals).all()
            if k == 0:
                assert .5 < vals[0] < .75 and 0 < vals[3] < vals[4] < 1.
                assert abs(vals[7]-1) < 6*se[7]
            else:
                assert vals[1] < 0 and abs(vals[9]) < 6*se[9]
                if k == 2:
                    assert vals[-2] < 1e-11 and abs(vals[7]-vals[6]) < 1e-10
            print(label, ' '.join(f'{v:.6g}+/-{e:.3g}' for v,e in zip(vals,se)))
        cold, hot = score(test[::2])[0], score(test[1::2])[0]
        print(f'cold-hot P={cold[0]-hot[0]:+.5g} qhi={cold[6]-hot[6]:+.5g}')
        # Stability under omission of a training chain. The validation ledgers
        # are not refitted. No model choice is based on these numbers.
        q = [evaluate(group, L, fit(group, L, np.delete(np.arange(CHAINS//2), i)))[6]
             for i in range(CHAINS//2)]
        print(f'omit one train chain, test qhi range [{min(q):.5f},{max(q):.5f}]')


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    args = ArgumentParser()
    args.add_argument('--full', action='store_true')
    args.add_argument('--lean', action='store_true')
    args.add_argument('--selftest', action='store_true')
    args.add_argument('--jobs', type=int, choices=range(1,9), default=8)
    opt = args.parse_args()
    if opt.full or opt.selftest:
        replay(opt.full, opt.jobs)
    if opt.lean:
        audit()
    summarize()
    for flag in (False, True):
        kappa, q, result, strip = certificate(flag)
        print('CT partial Wilson input' if flag else 'CT full Wilson input',
              f'kappa={kappa[0]:.9f} p={q[0]:.9f} inner_chi19={result}')
    from guards import controls, flow
    flow()
    controls()
    print('PASS finite diagnostics and arithmetic checks only')


if __name__ == '__main__':
    main()
