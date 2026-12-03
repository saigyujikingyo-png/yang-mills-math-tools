# 有限 Wilson 圆的双端波函数与好窗长度

[两盒系数和复算](math_tools/handoffs/2026-12-03/finite-circle-wall/README.md) · [同一有限周期的证明](math_tools/handoffs/2026-12-03/finite-circle-wall/PROOF.md) · [平坦墙下界及改进窗口](math_tools/handoffs/2026-12-03/finite-circle-wall/WINDOW.md) · [上游式 (3) 至 (8) 复核](math_tools/handoffs/2026-12-03/finite-circle-wall/AUDIT.md) · [工具卡](math_tools/handoffs/2026-12-03/finite-circle-wall/card.json)

两张对跖片各向外移 s 步，在原热圆测外移后条件均值的平方。另给坏段按波函数原范数付费的公式及必要的热修正。最坏端权的平坦好窗长度不能为常数。真实真空权和完整物理桥各自保留。

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/finite-circle-wall
python3 -B "$p/check.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --source --lean
~~~

快速验证只用标准库，完整验证另需 NumPy 与 Lean 4.36.0 的 Std。包内附固定上游原稿、脚本和已有两盒事件的输入报告。没有新建 Wilson 生产样本。按随附 MIT 许可开放。
