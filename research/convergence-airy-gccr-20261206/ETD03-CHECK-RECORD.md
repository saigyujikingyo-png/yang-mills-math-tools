# ETD-03 check record

Proof: CB4-AFFINE-BLOCK-PAIR.md, commit 227cb1515d6c1362445c2c26eab530789e223a08.

Actual local execution without optimization, Python with NumPy, SciPy, mpmath. The downloadable checks archive provided in the chat contains all three scripts, stdout logs, and the manifest below; the archive bytes themselves are not committed here. Reproduction: run affine_checks.py, pair_checks.py, and reflection_checks.py from the extracted directory. Pair checks import rank from affine_checks.py. The exact arithmetic checks use Fraction; the character computations have an analytic omitted series tail but the numerical arithmetic is not interval certified. No actual weak-coupling Wilson ensemble was sampled.

```
affine Fourier controls 512 compositions 128 conditional rank domination 8192
11-face private-rank bad probabilities v=.05,.1,.5,1,2,10: [0.02360338506396939, 0.0869981618246055, 0.7698310169740161, 0.9711447492904447, 0.9989416559706366, 0.9999999869476219]
exact Haar witness gate beta 0.0308 alpha 0.42 kappa 0.645 edge upper 0.13955875989107042 b upper 2.4537865203714523e-05 p upper 2.4537263111659822e-05
actual geometry (2, 2, 2, 2) pair faces 11 private types [5, 5, 1] boundary rank 11 retained disk []
actual geometry (4, 4, 4, 4) pair faces 11 private types [5, 5, 1] boundary rank 11 retained disk [((0, 0, 0, 0), 0, 1), ((0, 3, 0, 0), 0, 1), ((3, 0, 0, 0), 0, 1)]
actual signed pair actions 128 max error 1.1102230246251565e-15 orthogonality 5.551115123125783e-16
pair radial vs high precision character checks 68 max log error 9.947598300641403e-14 refinement 2.5579538487363607e-13
orthogonal paired-field reflection checks 1024 max norm identity error 1.1102230246251565e-15
```

SHA256 of exact local files:
```
dc421c4b0d363520464b024a834014d71f945293113ee91a71d57583c39618fb  affine_checks.py
102a6386be377a91870dd42f1add40152ec2d9690c5aa41c6a5ece2d93fbf610  pair_checks.py
4bc89bd1b2842a66ed2ca18a4402681d79e63782e8d195e62f2bc47c8d9a71dc  reflection_checks.py
200744c4ef0f10d3588909eac3f8dcf43604c68fd00296519492ca3299f5e8dd  affine_checks.log
0191c51a55d110afb88175deff4edda255b1b5119c659dc2777f99b0679e717e  pair_checks.log
79d6a166efe8bd36dfd5e5f8c79f3c93be468f1fed5ea17ed119cfb05e05b273  reflection_checks.log
```

ETD ticket status: exact positive block composition and two-link conditional exchange proved in draft; fixed-block uniform absolute oscillation fails on a retained-boundary disk. Non-Abelian collective frame cost under actual matched physical-scale conditional laws remains OPEN. Next trigger: control surviving topology in coarse affine relation mixtures, or construct actual low-cost joint frame rotation and pay all magnetic signs. Independent audit and Lean status remain open.
