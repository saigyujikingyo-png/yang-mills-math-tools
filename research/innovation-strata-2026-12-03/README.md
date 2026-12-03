# 原 Wilson 高斯半步的电面截断和同源阈值

[证明、数据和复算](math_tools/handoffs/2026-12-03/innovation-strata/README.md) · [两个电面切口的有界公式](math_tools/handoffs/2026-12-03/innovation-strata/CUT.md) · [后验与分母](math_tools/handoffs/2026-12-03/innovation-strata/POSTERIOR.md) · [原链测量](math_tools/handoffs/2026-12-03/innovation-strata/MEASURE.md)

保留同一真空、同一外臂和同一分母。8,192 帧条件下的总体字典下端只限两盒。另一批 6,144 帧的分组和电面回测均未判定 Pz₂ 的真空正号。本包未解决四维质量间隙。

从解包目录执行以下命令。Lean 标量为可选项。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/innovation-strata/check.py --lean
~~~
