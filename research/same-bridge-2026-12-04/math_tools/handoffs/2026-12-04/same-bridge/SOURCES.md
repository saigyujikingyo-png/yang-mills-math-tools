# 本轮来源与可复核的用法

2026-12-04 查项目的 11 个公开来源，包括 arXiv 两个专题、INSPIRE、GitHub 项目与模型研究组。原包的匿名下载 SHA256 为 4f76bab9deeedc3319ab4a36becb41ecaf295c1d5e8220ce14b33f6719598959，压缩档含 101 项。独立解包运行 replay-all.py 的四个入口。此次打开上游公开帧重新按整链统计，没有新开 Wilson 链。[第 38 轮固定原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/16cdf696721b5c8638ff876937740597cf3ee3fa/research/transverse-mode-2026-12-04)

| 原文 | 对本次工作的具体用途 | 本地复核 |
|---|---|---|
| [Lüscher 的转移矩阵原文](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) | 有限 Wilson 片空间上的正转移与规范投影，支持真空变换的起点。本文端片谱尾、同源条件方差和数值另由原数据推导。 | 在非均匀平稳律上逐项枚举原圆和真空三片，检验 Hilbert–Schmidt 公式。 |
| [Fitzsimmons、Pitman 和 Yor 的 Markov 桥](https://www.stat.berkeley.edu/~pitman/370.pdf) · [Vigon 的同桥变换](https://numdam.org/articles/10.1214/10-AIHP391/) | 给定两端的桥和改变端点律可分开处理。原圆的闭合权与真空的基态因子在本文单独计算。 | 固定端点后留住第 144 片，改变圆长，检验中央核和各自分母。 |
| [Dybalski、Tanimoto 和 Stottmeister 的 11 月原稿](https://arxiv.org/html/2612.00046v1) | 作者讨论 Wilson 粗化、重整化条件及质量生成策略。此处沿用固定物理周期和同一截面后再去截止的检查问题。本轮未从原文取得三片行在无界物理尺度的定量输入。 | 固定源、相、物理半桥和热尾重算，检查裸格常数和迟滞尺度是否受控。 |
| [OpenAI 公开手稿及验证器](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6) · [Anthropic 的四篇格论手稿与 Lean](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) | 两次提交公开了可对照的形式化文件或验证流程。本卡采用可独立重算的算术断言，另存能够推翻满秩推论的有理正模型。格几何项目中的模型假设没有被移植为 Wilson 动力学。 | 用原帧重建精确协方差，再对零扰动和两个有符号扰动交叉核查；Lean 标量和分析证明分别列出。 |
