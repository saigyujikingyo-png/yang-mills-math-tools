# 12 月 3 日来源与可迁移步骤

`python3 -B math_tools/tool.py feeds` 的 GitHub、INSPIRE、arXiv 索引输出 SHA256 为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`，与上一轮在同一 48 小时窗。另查下列原文及作者仓库。

* [van Opheusden、Acerbi 和 Ma，arXiv:2001.03985v3](https://arxiv.org/abs/2001.03985v3) 及[维护者的实现](https://github.com/acerbilab/ibs)，本次读取 README 的 Git blob 为 `46c091e80a1b5c641856ee2328b8c9491c3c96ae`。命中一次的调和和估对数概率。本文按端片地址的一位调用，推导共同前缀、不同条件律下的截断上端与内样本误差。484 个概率对与截断组合已复算，未假定原 Wilson 有低成本条件模拟器。
* [格点规范理论对偶与 Rényi 熵](https://arxiv.org/abs/2404.01987) 讨论可对偶化的规范系统和空间纠缠。此处研究普通转移的热 Rényi 熵，靠等距切片的平移不变性证明 (1)，没有把空间张量分解或对偶自旋公式移到 SU(2)。最小对照采用非秩一二态核，检查漏掉一半端点的正成本。
* [OpenAI 数学仓有限体积判据](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex) 的可迁移步骤是用真实配分且对纯体积项不敏感。本文改成同底两轴的 R 和时间弦 $\Psi_\tau$，逐个凸折点验算，不迁移二维模型常数。[十月构造中固定列表的分离上界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) 先固定标签、差分和距离，再对位置一致，故斜切审查中不允许先将簇数随细化增大。
* [Anthropic 的费马形式化说明](https://www.anthropic.com/research/formalizing-fermats-last-theorem)与[零点研究的独立说明及验证](https://www.anthropic.com/research/riemann-zeta)区分非形式推导、专家阅读与形式可验部分。本卡对 15 条有理代数单独查公理，对核级条件积分保留完整手证和数值对照。[DeepMind 的验证工程](https://deepmind.google/blog/introducing-alphaproof-code/)只作为检查实际执行接口的提示。上述公司公开资料均未提供本格族的长距熵上端。没有依据公开结果归因未公开的内部推理记录。

## 上游文件

[diagonal-return 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d7527f8b9d41c2498e2a07de5eb978f05d2848f3/research/diagonal-return-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-return/README.md) 的[独立包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/d7527f8b9d41c2498e2a07de5eb978f05d2848f3/research/diagonal-return-2026-12-03/wilson-diagonal-return-2026-12-03.zip) SHA256 为 `70615ce15408a911297e803fc1f1b5b0eb33a1c51388a15c1ed32000abc6713d`。已匿名读回和解包，38 项及上游三附录、18 条 Lean 标量已核。

[circle-pins](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/circle-pins-2026-12-03) 固定 `5d5f2796e58a56804068106dbe0bc6108330b158`，124 项，SHA256 为 `07461b3a91f9a33686e3f3fd107977abb32882bbe727ec159a4949642dbc1a4a`。本轮从种子重建 80 条原链 7680 帧，逐字节相同。两上游包除顶层说明、许可及清单外合并同名文件后有 [141 项](inputs.sha256)，逐项与当前输入核对。无新生产链。
