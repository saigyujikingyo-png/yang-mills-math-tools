# RR1–RR3 来源与读取范围

日期 2026-12-06；基线 `15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`。

## 1. 本轮受阻后新检索、实际打开的原始数学来源

### RR1：有界扰动的价格必须看所需比较的振幅

- Georg Menz、André Schlichting，*Poincaré and logarithmic Sobolev inequalities by decomposition of the energy landscape*，Annals of Probability 42(5), 1809–1884 (2014)。
- [arXiv:1202.1510v4](https://arxiv.org/pdf/1202.1510v4)，[DOI](https://doi.org/10.1214/14-AOP908)。
- 实际检索关键词：`Holley Stroock bounded perturbation Gibbs conditional measure oscillation logarithmic Sobolev primary paper`；`Bauerschmidt Bodineau Dagallier stochastic dynamics log Sobolev Polchinski Holley Stroock bounded perturbation review 2024`。
- 实际读取：Theorem 3.2 的有界振幅扰动陈述，以及其前后关于朴素指数价格与小扰动尺度的讨论。没有完整重放该论文的 LSI 证明，亦未声称读取 Holley–Stroock 原始证明。
- 迁移：在共同 even bridge 先固定其余变量，再计价剩余条件 log-density 振幅。
- 本包返回成果：(2.1) 的事件 odds 界由本包直接证明，不依赖 LSI 结论。

### RR2：必须比较实际 tilted 条件核

- Patrick Rebeschini、Ramon van Handel，*Comparison Theorems for Gibbs Measures*，Journal of Statistical Physics 157, 234–281 (2014)。
- [arXiv:1308.4117v1](https://arxiv.org/pdf/1308.4117v1)，[DOI](https://doi.org/10.1007/s10955-014-1087-7)。
- 实际检索关键词：`Rebeschini van Handel comparison theorems Gibbs measures Dobrushin 2014 arxiv1308.4117`；`Dobrushin comparison theorem oscillation local function inverse matrix I C Gibbs measure conditional boundary primary paper`。
- 实际读取：Corollary 2.6 的单点比较形式，Corollary 2.8 的矩阵条件，以及 TV 距离情形的说明。重点检查了行/列和范数差别；没有阅读或复核全文的所有 block comparison 推广。
- 迁移：对快变量余项作 t 插值；每个 t 比较两套实际条件核，保留边界差异向量而不付整个隐藏体积。
- 本包返回成果：(3.2) 与 (3.3)，另给有限随机扫描最大耦合证明和显式隐藏自旋反例。

### RR3：source-rooted connected clusters 控制相对归一化

- Daniel Ueltschi，*Cluster Expansions & Correlation Functions*，Moscow Mathematical Journal 4, 511–522 (2004)。
- [arXiv:math-ph/0304003v3](https://arxiv.org/pdf/math-ph/0304003v3)，[DOI](https://doi.org/10.17323/1609-4514-2004-4-2-511-522)。
- 实际检索关键词：`Ueltschi cluster expansions correlation functions theorem 1 2004 math-ph 0304003 rooted cluster bound`。
- 实际读取：§2 定义，Theorem 1 Eqs. (3)–(4)，以及 root-removal 证明 Eqs. (7)–(13)。读取范围足以确认 rooted 归一化中的 n 因子；没有把§4模型应用当作 Wilson RG。
- 迁移：相对 free energy 中完全避开源的 connected clusters 逐项取消；加强加权收敛余量吸收乘法残差引起的总 polymer size。
- 本包返回成果：独立写出的 (4.4) source-anchored 相对余项振幅与 (4.7) likelihood-weighted 坏集价格。

这三个来源是数学工具的原始研究论文，不是三家模型公司的新能力声明。三轮的真实性来自记录了受阻事件、实际新检索、精确 read-scope 及返回原门槛的改动。

## 2. 本轮只复用、没有重新审计的公开模型能力卡

本轮实际阅读了仓库 `event-rg-20261206/PUBLIC-METHOD-SOURCES.md` 和 `five-cycle-class-frame-20261206/PUBLIC-SOURCE-LEDGER.md` 中的既有卡与边界说明。以下链接用于溯源，未计入本轮新外部论文审计：

| 已有卡 | 本轮复用方式 | 未作出的声明 |
|---|---|---|
| [OpenAI O(4) 固定源码](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections)；[公开 YM 局部相对模块快照](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) | 保留联合积分、源与归一化；支持命中价格；RR3 只取消真正避开源的簇 | 未在本轮重新读取这些远端 TeX/Lean；未移植二维结论；未重放 Lean |
| [Anthropic 数学研究流程](https://www.anthropic.com/research/riemann-zeta)；[formal-math 快照](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b) | 明确失败尝试、陈述/证明/验证分层；反例作为永久门槛 | 未调用 Fable 或未公开内部模型；没有宣称审计过未公开推理过程 |
| [AlphaEvolve verifier 固定快照](https://github.com/google-deepmind/alphaevolve/blob/c42694909d50f92cb01c2d50916f022b1c7e74d1/omega/verification.ipynb)；[Aletheia 已发布成果](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia) | 精确可行输入与 rational acceptance；构造、敌对验证、修订相分离 | 未重放上游大计算；有限脚本不证明原 Wilson 的尺度一致性 |

## 3. 仓库内部依赖

- `RESEARCH-WORKFLOW.md`：本轮按 §8 的真实事件触发定义执行。
- `ETD07-FIVE-TRIGGERS.md`：真实共同 even bridge 与 finite-energy 证书失效位置。
- `five-cycle-class-frame-20261206/ENTROPY-CONDITIONED-CLASS.md`：条件参考质量不能丢失。
- `five-cycle-class-frame-20261206/ENTROPY-PHASE-TRANSFER.md`：joint law 与 sewing 权重不可换成 prior。

本包不再重复 killed-chain 容量/占据计价。向主线提交的是 coarse-to-fine 条件 law 转移及其明确未付输入。
