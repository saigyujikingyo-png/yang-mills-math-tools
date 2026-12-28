# 物理输入、外部工作与检查范围

核对日为 2026 年 12 月 13 日。本文使用的输入层次及相应固定原件见
[第 89 轮指定历史与实谱](../physical-seed89/SOURCES.md)。
固定[十月原定本](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)的
群、表示、裸作用、被接受的运行及原提取。每个有限原大盒先取细化极限，再沿大盒取第二层表。
所有辅助形状同参，保持四个轴的原物理时钟与共同压力减法。
主定理继承[实谱支](../../2026-12-12/physical-thermal85/ROOTS.md)、
[整数动量](../physical-shift87/INTEGER.md)、
[斜角解析](../physical-elimination89/RADIAL.md)、
[普通缝换基](../physical-shear86/CUBE.md)及
[原相计数](../../2026-12-12/physical-cooling85/RANK.md)等前轮纸面输入。
本轮没有重编全套上游 Lean，未将这些纸面引理当成已通过形式化的定理。
两层热谱的首根归一及全体简并都保留。中心扇区的专门比较只用基本 SU(2) 真实原格。

## 公开来源

沿用第 89 轮 [12 份原文的 Git 对象与摘要](../physical-elimination89/readings.json) 及扫描。
本轮另读了 [The p-adic Schanuel conjecture](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-p-adic-Schanuel-conjecture-December-11-2026/paper.pdf)
末段关于有限带横截、带孔复域和调和测度的处理。署名与研究状态按原定本。
可迁移的是按目标边界值反推一个全纯参数，再检验内部估计。
原文的算术横截、覆盖圆盘和孔的调和测度并不给出本项目需要的子指数谱检验。
[CONTOUR](CONTOUR.md) 独立构造割面的单叶函数，用边界值和无穷远耗散作反演，
按有理端点、复路径、边界误差和反向的有符号列逐项检查。没有从该预印本借用任何待证结论。

本轮运行工具箱的 feeds，沿用项目 48 小时缓存。
OpenAI 数学手稿条目按上段固定提交，核验仓、Gaugefields.jl、SDPB、
Anthropic 的费马及 formal-math、DeepMind 的 Superhuman 与 AlphaProof Nexus 未见改变本轮前提的新材料。
arXiv 两栏没有命中。INSPIRE 返回的近期条目未用于传递本轮热谱结论。

* 有限尺度、阿贝尔反向测试、热力学转变和小体积谱的核对及文献分别附在 [NEON](NEON.md)。
* 独立分析侧的[真实带桥和后验估计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8a84b03cbdc1f67f648201378f8cbafd5e94d1ec/research/bridge-spectrum-analysis-2026-12-13)
  使用同一实际两带的末层噪声、真根、旧胞和时间外部。
  已在工作区复跑该侧完整入口与 30 条 Lean 标量，核对 47 份摘要、
  16 份旧场、378 组带及 270 组圆盘试验。
  [POSTERIOR](POSTERIOR.md) 重新推导相应两向压缩和整数阶迹，
  [FRONTIER](FRONTIER.md) 单列有利报告上的信息损失与新幂次条件。
  相应模拟在 [band.py](band.py) 内重新生成。实际统一上端须由同一原族另付。
* 反向诊断包括[独立方向的滤子导数反例](../physical-uniform90/SQRT.md)、
  [两个自由横向模式](NEON.md)及[真实的非平凡中心荷](SEVEN.md)。
  这些例子各自针对相应的放宽步骤，不把中心荷当成局域真空中的粒子。
