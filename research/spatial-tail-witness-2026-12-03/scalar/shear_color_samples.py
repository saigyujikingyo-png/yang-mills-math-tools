"""Generate and evaluate the preselected two-box Wilson color response."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student


ROOT = Path(__file__).resolve().parents[1]
CARD = ROOT / 'math_tools/handoffs/2026-12-02/color-participation'
DESIGN = CARD / 'design.json'
DATA = CARD / 'color-frames.npz'
CPP = Path(__file__).with_name('shear_color_participation.cpp')


def generate(path, workers):
    design = json.loads(DESIGN.read_text())
    boxes = design['spatial_sides']
    jobs = [(side, chain) for chain in range(design['chains_per_box']) for side in boxes]
    with TemporaryDirectory() as folder:
        binary = Path(folder) / 'color-samples'
        subprocess.run(['g++', '-O3', '-march=native', '-std=c++17', CPP, '-o', binary], check=True)
        def run(job):
            side, chain = job
            args = [side, design['period'], chain, design['frames'], design['warmup'],
                    design['stride'], design['seed']]
            output = subprocess.check_output([binary, *map(str, args)])
            table = np.loadtxt(BytesIO(output), delimiter=',', ndmin=2)
            assert table.shape == (design['frames'], 20)
            assert np.isfinite(table).all() and np.all(table[:, 0] == chain)
            assert np.array_equal(table[:, 1], np.arange(design['frames']))
            return table[:, 2:]
        with ThreadPoolExecutor(workers) as pool:
            table = np.stack(list(pool.map(run, jobs)))
    table = table.reshape(design['chains_per_box'], len(boxes), design['frames'], 18).swapaxes(0, 1)
    np.savez_compressed(path, frames=table, design_sha256=sha256(DESIGN.read_bytes()).hexdigest())


def symmetric(x):
    shape = (3, 3, *x.shape[1:])
    out = np.empty(shape)
    for val, (i, j) in zip(x, zip(*np.triu_indices(3))):
        out[i, j] = out[j, i] = val
    return out


def working_bound(direction, jr, cr, norm_hi):
    direction = np.asarray(direction)
    jc = jr.mean(axis=-1) @ direction
    jw = ((jr[:, 1] - jr[:, 0])/2) @ np.abs(direction)
    products = np.outer(direction, direction)
    cost_hi = np.sum(np.maximum(products*cr[:, :, 0], products*cr[:, :, 1]))
    if cost_hi <= 0 or norm_hi <= 0:
        return None
    return float(max(0., abs(jc)-jw)**2 / (cost_hi*norm_hi))


def directions_for_rectangle(jr, cr):
    # In each sign orthant the lower response is linear and the upper cost is quadratic.
    # Cover every face. Re-evaluate each resulting rounded direction in the original rectangle.
    for signs in product((-1., 1.), repeat=3):
        signs = np.asarray(signs)
        sign_products = np.outer(signs, signs)
        costs = np.maximum(cr[:, :, 0]*sign_products, cr[:, :, 1]*sign_products)
        response = np.minimum(jr[:, 0]*signs, jr[:, 1]*signs)
        for count in (1, 2, 3):
            for choice in combinations(range(3), count):
                local = costs[np.ix_(choice, choice)]
                if np.linalg.eigvalsh(local).min() <= 0:
                    continue
                weights = np.linalg.solve(local, response[list(choice)])
                if np.all(weights>0):
                    vector = np.zeros(3)
                    vector[list(choice)] = weights/weights.max()
                    yield np.round(vector*signs, 12)


def analyze(path):
    design = json.loads(DESIGN.read_text())
    with np.load(path, allow_pickle=False) as inp:
        assert inp['design_sha256'].item() == sha256(DESIGN.read_bytes()).hexdigest()
        frames = inp['frames']
    assert frames.shape == (len(design['spatial_sides']), design['chains_per_box'], design['frames'], 18)
    rows = {}
    # Compare each bounded insertion with the finite spatial volume's time vacuum.
    # Both independent purity working endpoints are given in the source card.
    for side, box in zip(design['spatial_sides'], frames):
        chains = box.mean(axis=1)
        mean = chains.mean(axis=0)
        se = chains.std(axis=0, ddof=1)/np.sqrt(len(chains))
        width = student.isf(.05/(2*18*len(frames)), len(chains)-1)*se
        # S_8 < .43 in L=4. In L=6 the same conservative S_8 ceiling follows from S_6 < .43.
        N = design['period']
        padding = 2**16*(.43**((N-24)//8)+.43**(N//8))
        opts = {}
        for ensemble, pad in [('circle', 0.), ('vacuum_on_purity_events', padding)]:
            rect = np.stack([mean-width-pad, mean+width+pad], axis=-1)
            cr = symmetric(rect[12:])
            values = {}
            for i, j in enumerate(design['j']):
                wr = rect[4*i]
                jr = rect[4*i+1:4*i+4]
                possibilities = []
                for d in directions_for_rectangle(jr, cr):
                    bound = working_bound(d, jr, cr, wr[1])
                    if bound is not None:
                        possibilities.append((bound, tuple(d)))
                best = max(possibilities, default=(0., (0.,)*3))
                values[str((j-1)//4)] = {
                    'norm_interval': wr.tolist(), 'signed_response_intervals': jr.tolist(),
                    'individual_relative_lowers': [working_bound(d, jr, cr, wr[1]) for d in np.eye(3)],
                    'joint_direction': list(best[1]), 'joint_relative_lower': best[0]}
            opts[ensemble] = {'orders': values, 'gram_rect': cr.tolist()}
        rows[str(side)] = {'means': mean.tolist(), 'chain_se': se.tolist(), 'bounds': opts,
                           'hot_cold_first_response': [float(chains[d::2, 1].mean()) for d in (1, 0)],
                           'max_vacuum_padding_on_purity_events': padding}
    return {'sha256': sha256(path.read_bytes()).hexdigest(), 'boxes': rows}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('generate', 'report'))
    parser.add_argument('--data', type=Path, default=DATA)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.mode == 'generate':
        generate(args.data, args.workers)
    else:
        print(json.dumps(analyze(args.data), ensure_ascii=False, indent=2))
