"""Physical straight-path observables in their independent coarse-link Haar limit."""

import json
from itertools import product
from pathlib import Path

import numpy as np

from radial_shell_wilson_profile import interp_symbols, orbit_table, symbols_24


def kernel_weights(n, orbits, coordinates, first, second):
    multiplier = first[0]*second[0]
    kernel = np.fft.ifftn(multiplier[orbits].reshape((n,)*4)).real.ravel()
    assert kernel.min() > -2e-14 and abs(kernel.sum()-1) < 2e-12
    values = abs(coordinates)
    share_face = np.all(values <= 1, axis=1)
    face_dim = np.sum(values == 0, axis=1)
    return np.array([kernel[share_face & (face_dim == k)].sum() for k in (2,3,4)])


def exact_direction_weights(a, b):
    def points(radius):
        axes = [tuple(sign*radius if j == i else 0 for j in range(4))
                for i in range(4) for sign in (-1,1)]
        return axes + [tuple(x*(radius//2) for x in d) for d in product((-1,1), repeat=4)]
    bins = [0,0,0]
    for inner in points(a):
        for outer in points(b):
            offset = [abs(x-y) for x,y in zip(inner,outer,strict=True)]
            dim = offset.count(0)
            if max(offset) <= 1 and dim >= 2:
                bins[dim-2] += 1
    return np.array(bins)/576


def computation():
    n = 12
    shapes, orbit, coords = orbit_table(n)
    d24 = symbols_24(n, shapes, 4)[0]
    data = np.genfromtxt(Path(__file__).with_name("radial_shell_source_limit_batches.csv"),
                         delimiter=",", names=True)
    batches = np.unique(data["batch"])
    assert len(batches) == 24 and all(np.all(data["k"][data["batch"] == i] == [2,3,4])
                                      for i in batches)
    v_raw = np.array([1,6,24])/2304
    raw = data["raw"].reshape(-1,3)
    errors = raw.std(axis=0, ddof=1)/np.sqrt(len(batches))
    assert np.all(abs(v_raw-raw.mean(axis=0)) < 6*errors)
    smoothed = data["smoothed"].reshape(-1,3)
    v_smooth = smoothed.mean(axis=0)
    results = {"samples_per_batch":16384, "batches":len(batches),
               "raw_exact_V234":v_raw.tolist(),
               "raw_MC_V234":raw.mean(axis=0).tolist(), "raw_MC_se":errors.tolist(),
               "smoothed_MC_V234":v_smooth.tolist(),
               "smoothed_MC_se":(smoothed.std(axis=0,ddof=1)/np.sqrt(len(batches))).tolist()}
    # Columns are covariance profiles with all squared norm in supports spanning
    # exactly a two-face, three-face, or the full four-dimensional cube.
    basis = np.array([[1/24,0,0],[1/4,1/8,0],[1,1,1]])
    for name, model in [("directions24", d24),
                        ("interpolated_24_48",interp_symbols(n, shapes, orbit, coords, 4, 24, 48)),
                        ("interpolated_40_80",interp_symbols(n, shapes, orbit, coords, 4, 40, 80))]:
        table = np.array([kernel_weights(n,orbit,coords,model[a],model[b])
                          for a,b in [(2,4),(2,2),(4,4)]])
        if name == "directions24":
            exact = np.array([exact_direction_weights(a,b) for a,b in ((2,4),(2,2),(4,4))])
            assert np.max(abs(table-exact)) < 1e-14
            table = exact
        def evaluate(v):
            cross, a, b = table @ v
            return cross/np.sqrt(a*b)
        vals = np.array([evaluate((smoothed.sum(axis=0)-row)/(len(batches)-1))
                         for row in smoothed])
        ext = table @ basis
        results[name] = {"mass_for_face_dimensions_2_3_4":table.tolist(),
                         "universal_loose_lower_numerical":ext[0].min()/np.sqrt(ext[1].max()*ext[2].max()),
                         "universal_upper_numerical":np.max(ext[0]/np.sqrt(ext[1]*ext[2])),
                         "raw_Haar_rho":evaluate(v_raw),
                         "smoothed_Haar_rho_MC":evaluate(v_smooth),
                         "smoothed_Haar_rho_jackknife_se":np.std(vals)*np.sqrt(len(batches)-1)}
    return results


if __name__ == "__main__":
    print(json.dumps(computation(), indent=2))
