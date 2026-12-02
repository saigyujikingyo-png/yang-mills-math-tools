"""Bare diagonal-traceless Wilson reflection pairs at two fixed physical lags."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
import subprocess

import numpy as np
from scipy.stats import t as student_t

SOURCE = Path(__file__).with_name('radial_shell_wilson_profile_data')
BASELINE = Path(__file__).with_name('trace_rest_archive_data')
ARCHIVE = Path(__file__).with_name('shear_wilson_archive_data')
PAIRS = tuple(combinations(range(4), 2))
BASIS = np.array([[1., -1., 0.], [1., 1., -2.]]) / np.sqrt([[2.], [6.]])
LENGTHS = (12, 24, 16)


def shear_modes(oriented):
    """Return electric and spatial E doublets before their common time centering."""
    hist = np.empty((len(oriented), 4, 2, oriented.shape[-1]))
    parts = np.empty((len(oriented), 4, 2, 2, oriented.shape[-1]))
    for time in range(4):
        space = [axis for axis in range(4) if axis != time]
        def face(a, b):
            return oriented[:, time, PAIRS.index(tuple(sorted((a, b))))]
        electric = np.stack([face(time, axis) for axis in space], axis=1)
        # Negative of the face perpendicular to i differs from sum_{j spatial, j!=i} p_ij
        # only by its spatial trace. That trace drops out of both E components.
        complement = np.stack([face(*(j for j in space if j != axis)) for axis in space], axis=1)
        hist[:, time, 0] = complement.mean(axis=1)
        hist[:, time, 1] = electric.mean(axis=1)
        parts[:, time, 0] = np.einsum('ai,fit->fat', BASIS, electric)
        parts[:, time, 1] = -np.einsum('ai,fit->fat', BASIS, complement)
    return parts, hist


def replay_chain(binary, length, chain):
    stem = f'L{length}_chain{chain:02d}'
    with np.load(BASELINE/(stem+'.npz')) as data:
        reference = data['faces']
    digest = sha256(reference.tobytes()).hexdigest()
    path = ARCHIVE/(stem+'.npz')
    if path.exists():
        with np.load(path) as data:
            if (str(data['reference_sha256']) == digest and float(data['reference_error']) < 5e-13
                    and data['parts'].shape == (*reference.shape[:2], 2, 2, length)):
                return stem, 'verified cache'
    job = subprocess.run([binary, str(length), str(chain), SOURCE/(stem+'_warm.csv')], capture_output=True)
    if job.returncode:
        raise RuntimeError(f'{stem}: {job.stderr.decode()}')
    oriented = np.frombuffer(job.stdout, dtype=np.float64).reshape(len(reference), 4, 6, length)
    parts, scalar = shear_modes(oriented)
    error = float(np.max(np.abs(scalar-reference)))
    if error >= 5e-13:
        raise ValueError(f'{stem}: previous magnetic/electric archive disagrees by {error}')
    with NamedTemporaryFile(dir=ARCHIVE, prefix=stem+'-', suffix='.npz', delete=False) as staged:
        staged_path = Path(staged.name)
    try:
        np.savez_compressed(staged_path, parts=parts, reference_sha256=digest, reference_error=error)
        staged_path.replace(path)
    finally:
        staged_path.unlink(missing_ok=True)
    return stem, error


def replay(workers):
    ARCHIVE.mkdir(exist_ok=True)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/'replay'
        subprocess.run(['g++', '-O3', '-march=native', '-std=c++17',
                        str(Path(__file__).with_name('shear_wilson_archive_replay.cpp')), '-o', binary], check=True)
        subprocess.run([binary, '--check'], check=True)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(replay_chain, binary, length, chain)
                    for length in (24, 12, 16) for chain in range(12)]
            for number, job in enumerate(as_completed(jobs), 1):
                print(number, 'of', len(jobs), *job.result(), flush=True)


def check_symmetry():
    projector = np.eye(3)-np.ones((3, 3))/3
    np.testing.assert_allclose(BASIS.T@BASIS, projector)
    for order in permutations(range(3)):
        rotated = BASIS[:, order]
        np.testing.assert_allclose(rotated.T@rotated, projector)
    rng = np.random.default_rng(736296)
    fields = rng.normal(size=(3, 4, 6, 8))
    parts, _ = shear_modes(fields)
    for time in range(4):
        space = [i for i in range(4) if i != time]
        def face(i, j):
            return fields[:, time, PAIRS.index(tuple(sorted((i, j))))]
        spatial = np.stack([sum(face(i, j) for j in space if j != i) for i in space], axis=1)
        electric = np.stack([face(time, i) for i in space], axis=1)
        diag = electric+(spatial+np.roll(spatial, -2, axis=-1))/2
        mode = parts[:, time, 0]+(parts[:, time, 1]+np.roll(parts[:, time, 1], -2, axis=-1))/2
        np.testing.assert_allclose(mode, np.einsum('ai,fit->fat', BASIS, diag), atol=2e-15)
        circular = np.roll(diag, -4, axis=-1)
        cartesian = sum((diag[:, i]-diag[:, j])*(circular[:, i]-circular[:, j])
                        for i, j in combinations(range(3), 2))/6
        np.testing.assert_allclose(cartesian, (mode*np.roll(mode, -4, axis=-1)).mean(axis=1), atol=3e-15)

    # A symmetric one-block insertion, with both arcs of the periodic trace.
    z = Fraction(2, 5)
    eigen = (Fraction(1), z)
    insertion = ((1, 3), (3, 2))
    for circumference in (12, 16):
        def pair(lag):
            return sum(a**(lag-1)*b**(circumference-lag-1)*insertion[i][j]**2
                       for i, a in enumerate(eigen) for j, b in enumerate(eigen))
        assert pair(2) == pair(circumference-2)
        assert pair(2)-pair(3) == 9*(1-z)*(z-z**(circumference-4))


def correlations(length):
    step = 2 if length == 24 else 1
    circumference = length//step
    chains, errors, contact_norms = [], [], []
    for chain in range(12):
        stem = f'L{length}_chain{chain:02d}.npz'
        with np.load(ARCHIVE/stem) as data, np.load(BASELINE/stem) as original:
            if str(data['reference_sha256']) != sha256(original['faces'].tobytes()).hexdigest():
                raise ValueError(f'{stem} does not match the historic scalar archive')
            parts = data['parts']
            errors.append(float(data['reference_error']))
        electric, spatial = parts[:, :, 0], parts[:, :, 1]
        shear = electric+(spatial+np.roll(spatial, -step, axis=-1))/2
        contact_norms.append(float(np.min((shear**2).mean(axis=(1, 2, 3)))))
        chains.append(np.stack([circumference**3*(shear*np.roll(shear, -step*lag, axis=-1)).mean(axis=(1, 2, 3))
                                for lag in (2, 3)], axis=-1))
    if max(errors) >= 5e-13:
        raise AssertionError('old scalar planes do not certify the input')
    return np.stack(chains), max(errors), min(contact_norms)


def contrast(data):
    near, far = data[..., 0], data[..., 1]
    return np.stack([near, far, near-far, near/2-far], axis=-1)


def results(length):
    records, error, min_norm = correlations(length)
    chains = contrast(records.mean(axis=1))
    mean = 1e3*chains.mean(axis=0)
    se = 1e3*chains.std(axis=0, ddof=1)/np.sqrt(len(chains))
    critical = student_t.ppf(1-.05/12, 11)
    print(f'L={length}: 1000 times G, H, G-H, G/2-H')
    for name, values in [('mean', mean), ('SE', se), ('simultaneous working lower', mean-critical*se),
                         ('positive chains', np.sum(chains>0, axis=0))]:
        print(name, values)
    print('G/H chain correlation', np.corrcoef(chains[:, 0], chains[:, 1])[0, 1], 'max replay error', error)
    print('smallest observed per-configuration RMS of E components', np.sqrt(min_norm))
    for group in (records[::2], records[1::2], records[:, :records.shape[1]//2], records[:, records.shape[1]//2:]):
        print('hot/cold or chain half: all four means', 1e3*contrast(group.mean(axis=(0, 1))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', action='store_true')
    parser.add_argument('--workers', type=int, default=18)
    args = parser.parse_args()
    check_symmetry()
    if args.replay:
        replay(args.workers)
    else:
        for size in LENGTHS:
            results(size)
