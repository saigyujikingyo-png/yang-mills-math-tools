# 12 月 3 日检索与审计边界

本轮仍在 48 小时窗口内，GitHub、INSPIRE、arXiv 项目索引 `python3 -B math_tools/tool.py feeds` 的输出 SHA256 为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。额外针对相关检测、假设检验和块范数检索了以下原始论文。

* [Hayashi 与 Tomamichel 的相关检测](https://arxiv.org/abs/1408.6894)用联合态和产品备择作假设检验。本轮只取经典两张端片，产品备择固定为真实边缘的独立积。有限格的 Schatten 四次上界和重入端估计由 [LONG (7)–(8)](LONG.md)单独推导，不使用独立同分布复制的渐近指数。
* [Wang 与 Renner 的单次检验](https://arxiv.org/abs/1007.5456)以及[光滑相对熵比较](https://arxiv.org/abs/2501.12447)启发把小概率重态从证明中显式扣除。此处只用一个判别函数、两种期望和真实谱投影，没有把链帧当成同分布独立资源。最小反查是单重态热权 $1/P$，总秩接近 $e^{\sqrt P}$ 的严格正核。
* [Audenaert 的块范数研究](https://arxiv.org/abs/math/0505680)涉及正块矩阵与特定范数压缩的方向。本轮把任意标签块的 Hilbert–Schmidt 范数作为矩阵元，仅通过分块 Cauchy 验证原长圆 (8)。在 [COOL](COOL.md) 另证双倍圆开方表与真实振幅的距离，未预设开方表正定。近投影模型与未读旁观因子分别检验充分和失效情形。
* 官方模型资料与 GitHub 参考版本延用[本日已核来源](../cycle-entropy/SOURCES.md)。沿用 OpenAI 有限体积判据中保留所有扇区和真实热迹的做法。参考 Anthropic 的形式化审查流程，单列可由 Lean 复算的精确标量、需要手证的算子估计和只作样本检查的量。未发现直接支付普通四维指定族上 (9) 的外部定理。

## 依赖锁定

[face-library 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c25a3bbfcae2cf6540a560e5477b49b515cff49f/research/face-library-2026-12-03/math_tools/handoffs/2026-12-03/face-library/README.md) 的[50 项独立包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/c25a3bbfcae2cf6540a560e5477b49b515cff49f/research/face-library-2026-12-03/wilson-face-library-2026-12-03.zip) SHA256 为 `bd4043eedcc5728a93019471abdd91168d1d18a80a3601cec9368ff3bb8b153c`。匿名下载，逐个解压成员与本地核对，三份独立附录及 14 条 Lean 标量复算通过。第 265 阶段仍只作旧表回溯，单侧工作上端为旧预算约 20.911742 倍。旧根表没有给新同组后验。

[cycle-entropy 发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/cycle-entropy-2026-12-03) 固定 `ac3ee9003c4b92cfb0043b1c2a5a04c3ac81b45b`，160 项，SHA256 `40fa855d95b4917df1b7642ea77b0adb36a5872c07ad141e6cbb7c4627cee89c`。本轮两包去掉根说明、许可及总清单并合并相同文件后 [179 项](inputs.sha256)。本轮两周期的额外列由原种子和原动作重算，[完整合同](WILSON.md)给逐帧检查。
