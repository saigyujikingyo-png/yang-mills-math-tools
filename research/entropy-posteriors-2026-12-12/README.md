# 从弱符号观测到短圆热熵

[独立研究说明](math_tools/handoffs/2026-12-12/entropy-posteriors/README.md) · [条件定理](math_tools/handoffs/2026-12-12/entropy-posteriors/SIGNS.md) · [平方协方差](math_tools/handoffs/2026-12-12/entropy-posteriors/SUSCEPTIBILITY.md) · [采样合同与反例](math_tools/handoffs/2026-12-12/entropy-posteriors/REPLAY.md)

沿用[第 51 至 54 轮熵补篇](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12)。在普通原场生成一张有微小偏置的二值标记表。只需对每个固定物理代理控制其完整条件均值平方。若在同一提取上此量趋零，短圆 \(t\sim C\log R\) 的热熵幂上端 \(\delta<3\) 和标记强度幂 \(\rho<3-\delta\) 给覆盖各相 \(\Delta\ge(3-\delta-\rho)/C\)。未知的两项是原格弱观测区间上的累计后验响应，以及短圆实际热熵上端。

下载 ZIP 后从解压根目录执行以下命令。第一行只用 Python 标准库。第二行用 NumPy、SciPy 和 16 份公开原场，匿名下载至内存后验总散列。也可改为 `--fields scalar/mixed_paired_cover_probe_data` 读取已有原场。

```sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/entropy-posteriors/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/entropy-posteriors/replay.py --published
```
