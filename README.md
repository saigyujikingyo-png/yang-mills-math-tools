# Yang–Mills Math Tools

Reusable Lean proofs, exact rational certificates and lattice calculations for studying the mass gap of four-dimensional pure Yang–Mills theory. Each method records its hypotheses, conclusion, scope and the missing physical estimate. The project starts with the Wilson formulation for SU(2). Contributions in English or Chinese are welcome.

四维纯杨–米尔斯质量间隙的研究工具。可从[工具与路线](METHODS.md)选择命题，沿其假设查找能接入的上一步。形式化覆盖有限谱算术、有序环中的误差比较及通量投影。各向同性弱裸耦合上统一的红外衰减仍待建立。[十月构造的公开核验](https://github.com/yang-mills-group/YM)

## Verify a certificate

Install Git, Python 3.10 or later and elan. The package uses the Lean standard library and pins Lean 4.32.0. These commands run from the repository root. [Install elan](https://lean-lang.org/install/)

~~~bash
elan toolchain install leanprover/lean4:v4.32.0
python3 -B math_tools/tool.py lean
python3 -B -m unittest discover -s math_tools -p test_math_tools.py -v
python3 -B math_tools/tool.py bound --blocks 10 --per-block 1/2240 --k 3
python3 -B math_tools/tool.py bound --delta 1/10 --cut-error 1/100 --k 4 --emit-lean \
  | python3 -B math_tools/tool.py explore -
~~~

The first sample assumes a certified blockwise squared Hellinger error at most 1/2240 for each of ten blocks. The resulting three-period deficit is at most 2/343 for a finite list of rational relative spectral weights. The last command generates a Lean proof with the short-circle and trace hypotheses visible and checks it in the kernel. To try a new implication, write a file beginning with `import YMTools` and pass its path to `explore`. The source and axiom audit are both included. [Lean declarations](math_tools/lean/YMTools.lean) · [Examples and audit](math_tools/lean/Audit.lean)

## Compare three time periods

At periods `r`, `2r` and `4r`, a finite nonnegative rational spectrum with vacuum weight one satisfies `Z(2r)^3 ≤ Z(r)^2 Z(4r)`. With excited weights 1/2 and 1/4, the purity rises from 3/7 to 13/21 on doubling. The Lean proof uses a polynomial inequality. The same interpolation for finite real spectra follows from Lyapunov's inequality with exponents 1 and 4. [Finite spectra](methods/finite-spectra.md) · [mathlib theorem](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/MeanInequalities.html#Real.lyapunov_inequality_of_nonneg)

Write `S₂(r) = 2 log Z(r) − log Z(2r)`. Lean also verifies that after J doublings the initial entropy equals the sum of its J successive drops plus the final entropy. If every drop is at most K, the resulting upper bound is `S₂(2ᴶr) + J K`. A mass-gap argument using this bound still needs cutoff- and volume-uniform control of the drops and the final entropy on the physical Wilson trajectory. [Short-circle method](methods/short-circle.md)

## Find the tools for a research stage

To find the tools for a recorded research stage, run `python3 -B math_tools/tool.py stage` or supply its number. The output shows curated methods, proofs, sources that changed after review and open assumptions. Stages 113 through 163 also support topic lookup when a stage has no dedicated method card.

The route `python3 -B math_tools/tool.py route endpoint-to-spectrum` starts from an on-circle lower bound for the loss of an endpoint observable. It includes the change of measure when the time circle is extended. For example, a loss of one ninth is exactly offset by a change-of-measure factor of nine eighths. To combine a workspace theorem with this library, run `python3 -B math_tools/tool.py explore --with-module MyLemma.lean proof.lean` with both imports in the proof. [Endpoint estimates](methods/sampling.md) · [Spectral criterion](methods/phase-test.md)

The route `python3 -B math_tools/tool.py route sign-replicas` uses independent positive bridges conditioned on the same endpoint, reference slice and translation label. Its certificate bounds the optimal sign error. With equal priors, the overlap of the two endpoint laws is twice that error. Using this bound in a fixed-circle product requires comparing its center-squared weighting with the product's two-arm weighting. [Method routes](METHODS.md)

## Reproduce numerical checks

The optional numerical programs use NumPy, SciPy and mpmath. The pinned versions were tested with Python 3.12. A strict analytical upper bound for the relative short-period trace loss at β = 2.299188, spatial size 6³, temporal size 8 and cutoff j < 40 lies below 4.70 × 10⁻¹⁵. The Lean example uses this upper bound as an explicit hypothesis. Computing the truncated purity requires additional information.

~~~bash
python3 -m pip install -r requirements-computations.txt
python3 -B -m scalar.physical_spin_cutoff
python3 -B -m scalar.opposite_slice_purity
python3 -B -m scalar.bridge_recursion
python3 -B -m scalar.physical_phase_pressure
~~~

## Contribute

For a theorem, include its assumptions, the branch of the argument it supports and a reproducible Lean statement or numerical check. For a counterexample, give the geometry, transfer operator and order of limits. Issues and pull requests can also supply independent comparisons with published work. The repository uses the [MIT license](LICENSE). Cited papers and external code retain their respective terms.

The research host checks for changes every minute while its monitor is running. Before publishing a changed release it builds the Lean proofs, runs the regression suite and reproduces the four numerical programs in a clean source directory. Each published release includes the SHA-256 digest of every payload file. [File manifest](release-manifest.json) · [Issues](https://github.com/saigyujikingyo-png/yang-mills-math-tools/issues) · [Pull requests](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pulls)

## 研究阶段与公开工具

| 阶段 | 本版关联的工具 | 可调用范围 |
|---|---|---|
| 七十六 | [thermal-limit](methods/thermal-limit.md) · [phase-test](methods/phase-test.md) | 假设和适用条件见相应工具卡 |
| 八十 | [bridge](methods/bridge.md) | 假设和适用条件见相应工具卡 |
| 八十二 | [bridge](methods/bridge.md) | 假设和适用条件见相应工具卡 |
| 八十三 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 八十七 | [limit-counterexample](methods/limit-counterexample.md) | 假设和适用条件见相应工具卡 |
| 八十九 | [open-block](methods/open-block.md) | 假设和适用条件见相应工具卡 |
| 九十 | [open-block](methods/open-block.md) | 假设和适用条件见相应工具卡 |
| 九十一 | [mesoscopic](methods/mesoscopic.md) | 假设和适用条件见相应工具卡 |
| 九十四 | [short-circle](methods/short-circle.md) · [thermal-limit](methods/thermal-limit.md) | 假设和适用条件见相应工具卡 |
| 九十五 | [block-purity](methods/block-purity.md) · [short-circle](methods/short-circle.md) · [finite-spectra](methods/finite-spectra.md) | 假设和适用条件见相应工具卡 |
| 九十八 | [block-purity](methods/block-purity.md) · [short-circle](methods/short-circle.md) · [finite-spectra](methods/finite-spectra.md) | 假设和适用条件见相应工具卡 |
| 九十九 | [mesoscopic](methods/mesoscopic.md) | 假设和适用条件见相应工具卡 |
| 一百 | [wall](methods/wall.md) | 假设和适用条件见相应工具卡 |
| 一百零一 | [neutral-wall](methods/neutral-wall.md) · [flux](methods/flux.md) | 假设和适用条件见相应工具卡 |
| 一百零二 | [phase-test](methods/phase-test.md) | 假设和适用条件见相应工具卡 |
| 一百零三 | [swap-boundary](methods/swap-boundary.md) | 假设和适用条件见相应工具卡 |
| 一百零四 | [spin-cutoff](methods/spin-cutoff.md) | 假设和适用条件见相应工具卡 |
| 一百零五 | [spin-cutoff](methods/spin-cutoff.md) · [neutral-wall](methods/neutral-wall.md) | 假设和适用条件见相应工具卡 |
| 一百一十二 | [short-circle](methods/short-circle.md) · [finite-spectra](methods/finite-spectra.md) | 假设和适用条件见相应工具卡 |
| 一百二十二 | [phase-test](methods/phase-test.md) | 假设和适用条件见相应工具卡 |
| 一百二十六 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 一百三十六 | [phase-test](methods/phase-test.md) | 假设和适用条件见相应工具卡 |
| 一百五十一 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 一百五十六 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 一百五十八 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 一百五十九 | [phase-test](methods/phase-test.md) | 假设和适用条件见相应工具卡 |
| 一百六十 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 一百六十一 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 一百六十二 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
| 一百六十三 | [sampling](methods/sampling.md) | 假设和适用条件见相应工具卡 |
