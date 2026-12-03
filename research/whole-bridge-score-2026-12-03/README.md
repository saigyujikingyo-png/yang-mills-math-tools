# 固定物理整片桥的单场判据与纯电分离

[结论和复算](math_tools/handoffs/2026-12-03/whole-bridge-score/README.md) · [单场判据及正交见证](math_tools/handoffs/2026-12-03/whole-bridge-score/PROOF.md) · [纯电 SU(2) 的严格对照](math_tools/handoffs/2026-12-03/whole-bridge-score/ELECTRIC.md) · [有限圆合同和两盒训练档](math_tools/handoffs/2026-12-03/whole-bridge-score/AUDIT.md) · [工具卡](math_tools/handoffs/2026-12-03/whole-bridge-score/card.json)

固定物理时间厚度，同一纯电 SU(2) 矩形族的整片桥相对下端超过 .27657095。只依赖各自空间片的得分即使允许任意跨边场、全部时间平移并精确积分时间链接，在随时间细化扩盒时也会丢失全部统一余量。另给同一有限圆的交叉成本修正和两个各向同性训练盒的三词复算。生产耦合的完整正下端仍待证明。

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/whole-bridge-score
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
~~~

需 Python、NumPy 和 Lean 4.36.0 的 Std。省略 --lean 即可只执行 Python 复算。包中无新生产样本，按随附 MIT 许可开放。
