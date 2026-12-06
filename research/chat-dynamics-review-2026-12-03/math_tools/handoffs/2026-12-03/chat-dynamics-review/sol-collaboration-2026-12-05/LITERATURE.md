# 定向原文核对与公开模型方法更新

本轮检索由三个具体数学缺口驱动：相关先验下的局部信息比较、过滤过程的源方差、规范退化中的加权能量。没有声称穷尽全部文献，也不访问或推断模型未公开的内部思考。新推导依靠文中列明的解析论证；原文阅读范围逐项如下。

## 1. 与本轮新估计直接相接的原始文献

| 文献 | 实际读到哪里 | 可使用的内容 | 适用限制 |
| --- | --- | --- | --- |
| [Chen–Eldan, Localization Schemes, arXiv:2203.04163v2](https://arxiv.org/html/2203.04163v2) | 摘要、2.1.4 的高斯定位、3 节的方差守恒与 Proposition 21 | 用同一个过滤过程连接源方差保留与相应 Markov 转移的损失 | 必须先证明该过程的终点核就是目标物理核；不能仅依据辅助采样器混合 |
| [Polyanskiy–Wu, Application of information-percolation method to reconstruction problems on graphs, arXiv:1806.04195v2](https://arxiv.org/pdf/1806.04195) | 摘要、2 节与 4 节 Theorem 3 的比较和假设 | 逐边用擦除替换观测；4 节比较允许潜变量相关 | 独立先验下的连通性推论不能直接带到 Wilson；本轮对连续方向重证所有先验的 L² 收缩 |
| [Polyanskiy–Wu, Strong data-processing inequalities for channels and Bayesian networks](https://people.lids.mit.edu/yp/homepage/data/simple-IMA.pdf) | 6 节 Propositions 15–16 及对应比较 | 擦除通道与统一信息收缩的关系，逐通道条件比较 | 每次替换后先验都变了，必须使用对任意后验先验成立的常数 |
| [Abbe–Boix, An Information-Percolation Bound for Spin Synchronization on General Graphs, arXiv:1806.03227](https://arxiv.org/abs/1806.03227) | 摘要与模型范围 | χ² 信息、图的擦除与重构之间的联系 | 原问题的独立二值顶点标签不是实际 Wilson 链接先验 |
| [Bandeira–Singer–Spielman, A Cheeger inequality for the graph connection Laplacian, arXiv:1204.3873](https://arxiv.org/abs/1204.3873) | 摘要 | 连接矩阵的近退化与相容规范框架的关系，作为后续方向 | 本轮没有移植其定理，也未从图连接谱推导物理质量谱 |
| [NIST DLMF 10.25.2](https://dlmf.nist.gov/10.25.E2) 与 [10.40.1](https://dlmf.nist.gov/10.40.E1) | 两条 Bessel 级数/渐近公式 | Riccati 正则分支的精确 `0F1` 表示及对数代价 `p/2` | `0≤p<1` 的零点比较需要 `g=O(t)`；只写 `g(0)=0` 不够 |

本轮最有用的外部连接是擦除比较。其信息论原文并没有替我们证明 Wilson 的集体响应；它使“局部改变被所有角向读数重新看见的概率”可以按改变的区域计费。规范叶删除与非阿贝尔 2-core 是本轮接入该方法所需的额外论证。

## 2. OpenAI 官方仓库的新更新

本轮 API 读到 `openai/math` 的最新提交为 [`231fff3d84657fd4e36282e32c099d048bbe6b68`](https://github.com/openai/math/commit/231fff3d84657fd4e36282e32c099d048bbe6b68)，提交时间 2026-12-05 01:03:54 UTC，合并 [PR #7](https://github.com/openai/math/pull/7)。新增 381 家族六份四维光滑拓扑相关稿件。

读取了 [381 形式化范围说明](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/381.md)、PR 声明、若干原稿方法段落，并完整阅读第五稿 [E-curvature](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-exact-Yamabe-invariant-of-an-exotic-four-sphere-December-4-2026/build/E-curvature.tex) 这一节。没有完整审查六稿，没有运行其 Lean 或 Comparator。PR 本身说明，准备该 PR 时未运行 Lean/Comparator；形式化目标与 Yamabe 精确值、无限性等其他论文结论的覆盖范围也有区分。因此这里记录作者公开声明与可提取方法，不把元数据当作独立数学核验。

可复用的方法组织有三项：

- **把等号分解为若干非负缺陷同时为零。** 曲率段从能量恒等式逐项逼出平行张量，再分析其联合 holonomy 的不变向量。与我们的 `production−2Δ_orb` 接口相近：尽量保留原恒等式中的正负结构，明确什么状态会同时接近等号。
- **在联合分布上证明表示限制。** 该段使用联合 holonomy 子群的 Haar 边缘与 Hölder/Schur 计算。Wilson 的随机环分布通常不具备这里的 Haar 联合结构，不能直接拿“不变维数至多二”的结论来界 Wilson 张量。可以借鉴逐项列清所需联合分布假设的方法。
- **严格不等式与统一余量分别处理。** 同一稿的曲率能量对每个光滑度量严格大于下确界，但存在逼近该下确界的退化序列。它给本项目一个直接的反面提醒：全盒有限对象都排除等号，仍然需要近等号紧致性或定量稳定性，才可能推出共同质量下界。

其他选读段落涉及受控 bubble tree、neck separation、charge 编码，以及 sweep 算子的首项配对。这里没有把超对称/monopole 工具当成纯 Wilson 规范理论已成立的估计。

另外选读旧固定版 `3344da59991ed94f9ba711217b29c1d760badfa6` 中第 093 家族的 [06-matrices.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-dimension-free-logarithmic-Sobolev-inequality-for-subgaussian-log-concave-measures-September-23-2026/build/sections/06-matrices.tex) 前部：单槽约化、`ρ=ΨΨ*` 与矩阵平方根、加权迹及高次带平均。其提示是避免以最小非零特征值作分母；需要逐项保留层级饱和输入。它不提供本轮“低秩帽上的源张量能量”所缺的一致界。

## 3. Anthropic 官方更新范围

本轮查询 `anthropics/formal-math` 的最新提交仍为 [`6bb031d7ecd6f25331359cd20e5d4333f389da9b`](https://github.com/anthropics/formal-math/commit/6bb031d7ecd6f25331359cd20e5d4333f389da9b)，2026-12-02 18:16:55 UTC，对应此前不变子空间工作。没有发现比该提交更新的正式仓库条目。

这轮没有重新完整审阅不变子空间稿，也没有把非自伴构造算子移作 Wilson 的物理转移。可继续吸收的是：有限阶段构造中保留上一阶段定量性质、把误差列成可迭代账本、对所需不变量单独核查。实际非交换辅助更新的增益须用原 Wilson 同源响应测量来支付。

## 4. 下一轮搜索应当提出的精确问题

1. 能否构造真实形状后验的耦合，在同一径向标签下保留固定源差，同时使改变的 2-core 有可积大小？应比较 disagreement coupling、cluster expansions、因子化 Poincaré 与条件方差分解的假设，避免先行假定所求混合。
2. 能否对 `B_N` 和水平混合张量证明带方向的耗散不等式，优先使用后验轨道协方差所给的 `Δ_orb`？任何新的凸性假设都应先检查是否在实际弱耦合 Wilson 轨迹成立。
3. 小秩坏帽是否可由源特定的稳定秩、可交换性缺陷或近等号分类控制能量？随机子空间维数小不足以回答这一问。

这些问题的共同要求是：控制量应可在同一源类上组成完整矩阵，并有可核对的扩盒、细化常数。每条候选方法先送入本包的非阿贝尔桥、冗余远环、局部固定和和真正终点校准的高斯对照。
