# 公开原文和使用范围

核对日为 2026 年 12 月 13 日。各条按可直接核验的版本列出。
文献给出的模型和本目录的 Wilson 推导分开计证。

## 指定构造

* [OpenAI-YM-20261028，固定提交的 EveryPhase/Extension.lean，第 50–74 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L50-L74)。
  复核本地同号十月树与公开文件。逐相重构所保留的低能、热估计有其指定的场词和量词，
  未从中读出全迹短圆阈值或公共正质量隙。最小复核是把该文件的
  `light`、`heat` 所涉向量与 [VARIABLE (61)](VARIABLE.md)
  要求的全部普通热根逐项比对。
* 本目录采用先固定物理盒细化，再沿同一原列取大盒聚点的
  [历史与输入](../../2026-12-12/physical-rg83/INPUT.md)、
  [形状表](../../2026-12-12/physical-audit84/PROFILE.md)、
  [普通压强](../../2026-12-12/physical-thermal85/PRESSURE.md)
  及 [原盒秩传递 (73)](../../2026-12-12/physical-cooling85/RANK.md)。
  逐相下界依赖最后一项。仅有热谱表时只作该表上的结论。

## 动量、复几何和插值

* Leonardo Giusti、Harvey B. Meyer，
  [Implications of Poincaré symmetry for thermal field theories in finite-volume，arXiv 1211.6669v1](https://arxiv.org/pdf/1211.6669v1)，
  第 3–4 节，尤其 (3.5)。广义周期与动量特征函数的几何可用于检查
  [AUDIT](AUDIT.md) 的换基。连续旋转所需的假设更强。
  最小检查是固定整数周期基、验证体积和残余平移，再判断该步是否还用了额外旋转。
* Arthur Jaffe、Christian D. Jäkel、Roberto E. Martinez II，
  [Complex Classical Fields and Partial Wick Rotations，arXiv 1302.5935v1](https://arxiv.org/pdf/1302.5935v1)，
  第 VI 节命题 VI.1。圆周 \(P(\phi)_2\) 的谱条件使用特定复泛函、
  Feynman–Kac 关系与反射正性。可检验的对应步骤是把复速度的实部
  正性写成 \(H+vP\) 的谱下端。本目录仅有实角扭迹与普通、对角两个
  正时间方向，尚缺该复泛函的 Wilson 版本，故未套用其线性锥。
* Christian D. Jäkel、Florian Robl，
  [The relativistic KMS condition for the thermal n-point functions of the P(ϕ)₂ model，arXiv 1103.3609v3](https://arxiv.org/pdf/1103.3609v3)，
  定理 2.6 和 2.8。核对圆柱谱条件在热解析性证明中的输入方向。
  若把后续的热管域直接用于推出谱锥，会遗漏前面的 Heifets–Osipov 输入。
  [LOCAL](LOCAL.md) 另从有限格空带推局域矩阵元指数尾。
* Maxim Kontsevich、Graeme Segal，
  [Wick Rotation and the Positivity of Energy in Quantum Field Theory，arXiv 2105.10161v1](https://arxiv.org/pdf/2105.10161v1)。
  可容许复度量的框架提示要检查完整几何参数域。
  [PACKET (4)](PACKET.md) 只移动周长，保持真实角度。验证本项目
  能否构造包含复扭角的全纯族仍是单独问题。
* [NIST DLMF §3.3，Interpolation](https://dlmf.nist.gov/3.3)，
  第 (iii)–(iv) 小节。用于对照差商和 Newton 插值的记号。
  [HERMITE](HERMITE.md) 对重节点按总重数取导数，
  给出负幂函数在最小节点左侧的符号和全区间单边余项。
  [复算](check.py) 直接构造合流差商，并含一个最大节点右侧出现负值的反向例。

## 公开模型成果中的可移植检查

* [OpenAI 数学稿件目录，231fff3](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68)
  说明稿件来源及不同验证层次。另核对
  [Heisenberg 方向的形式化范围说明，主分支在核对日的页面](https://github.com/openai/math/blob/main/lean/docs/271.md)。
  该页列出的无限格结果限定最近邻、各向同性、\(d\ge3\)、正自旋、足够低的正温度和某个 KMS 态。
  采用其逐项对照方式，在 [首页](README.md) 分开有限格、辅助表、原相和常数输入。
  未把目录中的整组题目都视为该页面声称的形式化结论。
* [Anthropic，isp-hilbert-spaces，6bb031d](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces)
  对发现、稿件、Lean 形式化及研究人员阅读的署名见原目录说明。
  尤其核对 [DEVIATIONS](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/DEVIATIONS.md)
  关于证明路线和陈述差异的清单。采用其中把误差分拆并核对每个权因子的办法，
  在 [SCALE-AUDIT](SCALE-AUDIT.md) 中直接列出三轴扣费和幂次归一。
  最小反向测试是 \(31+2j\) 的扣费导致 \(D_{j+1}-3h\)。
  此处没有引用其不变子空间问题的数学结论。
* [Google DeepMind，AlphaProof Nexus 结果目录，0647711](https://github.com/google-deepmind/alphaproof-nexus-results/tree/0647711a71183c1ea492ad60860776617ce1ea88)
  分别列出系统生成的 Lean 输出与依证明结构撰写的人工自然语言稿。
  采用的检查是分开纸面定理、有限精确实例和未通过的推论。
  本轮没有对 Wilson 证明作 Lean 形式化。

## 候选筛选

GitHub、INSPIRE、arXiv 数学物理与格点方向沿用项目两日窗口内的公开源缓存，
覆盖 12 月 12 日 16:45 至 13 日 04:16 UTC 的各项读取。
Yang–Mills 公开核验仓该窗口的候选提交为
[319ecd5](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)，
本轮论证的指定树仍为首节的十月提交。
候选 [arXiv 2612.15713](https://arxiv.org/abs/2612.15713)、
[arXiv 2612.16889](https://arxiv.org/abs/2612.16889)
和 [INSPIRE 3235889](https://inspirehep.net/literature/3235889)
仅列为筛查记录，未用其摘要或题名支持任何估计。
上述公开方法页的核对也不构成对相应大型形式化工程的本地复编译。
