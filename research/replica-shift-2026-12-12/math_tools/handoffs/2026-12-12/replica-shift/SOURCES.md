# 来源及独立核查范围

本卡固定版本至 2026 年 12 月 12 日。以下链接是实际采用的输入或方法对照。物理极限部分沿用上游构造的明确前提。两个方向的机制和数值检查独立于上游的质量结论。

## 同日公开输入

| 固定输入 | 本卡使用与复核 |
|---|---|
| [十月的 PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L30-L81) | 记号、全群格点测度与先定周期细化的限序。未由这里的模型对照宣称真空物理量已经匹配 |
| [双份普通轴的原说明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03) 与 [Kuik 的 Gibbs 反演](https://doi.org/10.1007/BF01466768) | AXIS 逐项说明时间规下交替拼接、无耦合双份的相对平移、弱标记的局部条件 |
| [弱符号的原布局](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/642680d13d0bc729c83a87b7f053ac72b79fdbed/research/entropy-posteriors-2026-12-12) 和 [真实电核倾斜](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12) | 两组 14 与 9 项输入散列、五份报告重放。AUDIT 核对 KERNEL、PREDICTION、PRIVATE。SCALE 接 [高斯输运不等式](https://arxiv.org/abs/1806.06389)，只对指定高斯坐标使用 |
| [中性增长的单边乘子](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/51806165e1fa13191eeccc6d5e74c64b3010fb9e/research/neutral-growth-2026-12-12) | CURL (49) 使用固定群的单边比较。在其他群上须先核 CASIMIR (1) 输入。基本 SU(2) 有独立 Bessel 比证明 |
| [第 52 轮原场](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data) | 16 个同批文件的原链接用两种表示逐个重读。只检验符号、归一与三阶余量，详见 CALIBRATION |

## 三个上游离线包

以下三个包逐项核摘要、在独立解包目录执行上游入口。独立算术复核的范围见 CHECK59、CHECK60、PRESSURE。原稿中未付的物理上端不会因程序通过而成立。

| 包 | ZIP 项数 | SHA256 |
|---|---:|---|
| [grid-innovation](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1a318cb423730d54f139cc6f4bd90501cbc9c42a/research/grid-innovation-2026-12-12) | 64 | 67de20a99854d5f4a7cf14223cf9c7bb4c6e6f4633a5667bc00452436b694afe |
| [strip-tilt59](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f4b42d0bf4bc79e5b86c18fec09cca2024dac4a3/research/strip-tilt59-2026-12-12) | 67 | 3072cf1d131af78e8dc196dfd7b3ce982ed7ddfc805e0ef9397a9ecdef2136aa |
| [dual-innovation60](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12) | 58 | 67778a92cfd060a4d86496536a589d8e17e0fb05bd942aeadc4e71347f112b5b |

## 方法的可移植部分

本卡沿用同日 [pin-overlap 的来源清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a5ed30dd00719cedc686f1b3e58f2454aab7b40e/research/pin-overlap-2026-12-12/math_tools/handoffs/2026-12-12/pin-overlap/SOURCES.md) 的固定对照。参考 [OpenAI 手稿目录](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/README.md) 的输入区分，分别列出原场、极限和反例。[Anthropic 的 Hilbert 空间工程](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces) 启发把最小成本和是否取到分开。EXTEND 用带权热流闭包，不假设存在有界逆。对照 [AlphaProof Nexus 已公开范围](https://github.com/google-deepmind/alphaproof-nexus-results/blob/0647711a71183c1ea492ad60860776617ce1ea88/README.md)，在报告内单列精确标量、有限矩阵和未形式化推导。没有使用任何未公开模型、推理记录或未经核对的外部解题声明。
