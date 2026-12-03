# 原 Wilson 超阶损失、球帽余量和倍圆旋转

[总览、证明及复算](math_tools/handoffs/2026-12-03/shear-third-floor/README.md) · [两步与四步确定性系数](math_tools/handoffs/2026-12-03/shear-third-floor/CAPS.md) · [旋转缝更新](math_tools/handoffs/2026-12-03/shear-third-floor/ROTATION.md) · [真实切换记录](math_tools/handoffs/2026-12-03/shear-third-floor/SWITCH.md) · [单边和与混合差](math_tools/handoffs/2026-12-03/shear-third-floor/ORDER.md) · [原场集中反例](math_tools/handoffs/2026-12-03/shear-third-floor/CONCENTRATION.md) · [工具卡](math_tools/handoffs/2026-12-03/shear-third-floor/card.json)

在普通各向同性 SU(2) 真空中，把 Gini 偏置改写为倒数律混合后的最小值积分。两档四步下端分别为 .436408514B+.245956122T 与 .346271926B+.226367679T。额外保留两侧各一根原电键后，开放列相邻路径的能垒上端降至 11/8。另有原 Wilson 零动量剪切集中反例、独立第三项遗漏热权和无需短圆纯度的局部桥判据。

倍圆保留八个中心权，先读非恒等旋转标签。20 个新种子共 12,800 行。直接联合更新没有换旋转，降缝强度的副本梯出现完整往返。尚未取得标签合率的可信联合下端。给定确认档的 Pz₂ 仍容许零。没有得到扩盒、各向同性细化及无界传播阶一致的正质量间隙。

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/shear-third-floor
python3 -B "$p/check.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean --numeric
python3 -B "$p/pilot.py" --rebuild --jobs 4
~~~

快速版使用 Python 标准库。数值复核使用 NumPy 和 SciPy。36 项 Lean 检查只覆盖标量。种子流按 Ubuntu GCC 13.3.0 核验。MIT 许可。
