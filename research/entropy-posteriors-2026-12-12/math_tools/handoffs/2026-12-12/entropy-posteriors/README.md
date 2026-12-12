# 弱标记测量的上下端

**适用对象。** 以用户指定的十月构造及[第 54 轮有界源](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)为输入。沿用前一补篇的真实两端和 [Gram、热熵分母](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)。量词先固定物理盒细化，再沿同一提取扩盒。常数可随群、支撑相及固定词而变。

| 要回答的问题 | 直接可用的量 | 入口 |
|---|---|---|
| 怎样省去测量高维端片波函数 | 给每个有界实源独立发一枚偏置为 \(\sqrt r V_i\) 的符号。以前缀或全符号后验平方支付 | [SIGNS (2)–(4)](SIGNS.md) |
| 零强度已能做到什么 | 全群分离四向差 \(Q'(0)<1.001\)。所缺为积分区间的条件协方差平方 | [SUSCEPTIBILITY (5)–(9)](SUSCEPTIBILITY.md) |
| 如何直接核验上端 | 从普通原场发标记，固定标记分两条独立条件更新路径。允许有限步及有符号组合 | [REPLAY (10)–(12)](REPLAY.md) |
| 负对照与真实旧场有什么差别 | 符号乘积、稀有表、单臂失效各自独立。原场只给回溯读数 | [有理核验](RESULTS.txt) · [原场核验](FIELDS.txt) |

若短圆 \(t\sim C\log R\) 的 \(S_2\) 上端为 \(R^{\delta+o(1)}\)，每个所需的固定代理有 \(Q(r_R)\to0\)，而 \(r_R\to0\)、\(-\log r_R/\log R\to\rho<3-\delta\)，则各支撑相共同 \(\Delta\ge(3-\delta-\rho)/C\)。可用 \(r_R=1/\log R\) 令 \(\rho=0\)。这是有附加前提的推论。旧的轴反射判据仍独立适用。未取得生产格族的两项统一上端。

**复算。** 在解压根目录执行。第一条仅用标准库做有限有理核验，第二条需要 NumPy、SciPy 且只下载固定公开原件到内存。已有原件时用第三条替换第二条。两条原场入口的完整输出在本机相同。平台间末位浮点可能不同。

```sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/entropy-posteriors/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/entropy-posteriors/replay.py --published
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/entropy-posteriors/replay.py --fields scalar/mixed_paired_cover_probe_data
```

**来源对照。** [Guo、Wu、Shamai 与 Verdú](https://arxiv.org/abs/1004.3332)研究高斯观测的最小均方误差，启发按信号强度微分。本稿的二值观测由留一标记直接算出，分母不可照搬高斯公式。[Rebeschini 与 van Handel](https://arxiv.org/abs/1308.4117)的 Gibbs 比较法用于对照强耦合检验，本文在有限格写出具体单边联动。两者均未给本项目的弱裸耦合后验上端。[前稿来源表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/SOURCES.md)列出原格回拉和熵不等式的依据。未试图从公开论文推断未披露的内部权重或思维记录。
