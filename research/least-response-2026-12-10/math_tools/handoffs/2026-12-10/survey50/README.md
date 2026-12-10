# 第 50 轮外部复核与原场检验

**截至 2026 年 12 月 10 日 UTC 本次查阅，未从所核材料取得四维纯 \(SU(2)\) 普通 Wilson 连续极限的统一正质量下界。** [核验组结果索引](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/README.md)仍区分存在性、无限体积极限唯一性和质量隙。[Clay 问题页](https://www.claymath.org/millennium/yang-mills-the-maths-gap/)此时仍标示未解决。

本轮可直接给分析侧的结果有两项。

* [加权局域响应](RESPONSE.md)证明，在原 Wilson 格上，对归一正权 \(W\)，一致控制 \(E[W\log_+^2 W]\) 足以控制两张时间面的一边条件曲率。在任意局域权这一类里，单独控制任意 \(0<\alpha<2\) 阶对数矩均有反例。待审的是实际低能态的正权能否满足二阶界，以及如何控制多处有符号响应。
* [原热梯权重](weights.csv)显示，已有 \(4^3\) 数据上，把一个 16 格圆直接拆成两个 8 格圆，16,384 个权重中一个就占 99.7772%。用同一作用的 32 步桥，双向最差单步的权重有效样本比例仍有 27.13%。这是旧数据上的方法诊断，不能验收平衡性或推出质量隙。

## 核对了哪些版本

运行 `python3 -B math_tools/tool.py feeds` 后将 [12 月 3 日固定记录](../../2026-12-03/trace-star/feeds.json) 和 12 月 10 日公开源读回对齐。[来源清单](sources.json)给出缓存时间、8 个持续跟踪仓及 4 个补查仓的固定提交、查阅文件的 Git blob、3 组 GitHub 检索、12 个 INSPIRE 候选号、逐日 arXiv 编号以及 13 份 v1 PDF 的 SHA-256。缓存时点与提交时点分列，GitHub 的文件比较在 OpenAI 条目只返回 300 行文件记录。此处依版本说明及具体定理文件判读，未重编外部 Lean 工程，也未逐个校验证书。

|渠道|原文实际变更和量词|与本项目的关系|
|---|---|---|
|纯 YM 核验组|[十月源码 3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/README.md)取一套 Wilson 族，对每个严格递增的规定体积序列存在子列。先对避开碰撞的涂抹矩在固定体积细化，再扩盒，选真空相。[十一月源码 c1bb5a55](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/README.md#L3-L16)另给微扰匹配。核验仓 319ecd52 和[提交索引 923ac56b](https://github.com/yang-mills-group/submissions/blob/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/README.md)最近提交均为 11 月 25 日。|十月有人署名的评估和十一月人监督下生成、人工复核有限的评估须分开。两种核验均未给定相中全部正能的统一下端。|
|OpenAI 数学|[历史记录 231fff3d](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/history.md#L5-L18)比 3344da59 多两个提交，手稿标 12 月 4 日，UTC 合入 12 月 5 日。新增家族 381 六篇四维球面稿及形式化材料。内部模型的[解答文件](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/OAI/Geometry/SmoothPoincare.lean#L71-L82)以异球面存在性否定四维光滑庞加莱命题。|“非阿贝尔单极子”和“四维”出现在几何论文中，不提供 Wilson 谱估计。应分开读挑战、解答及[检查配置](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/ComparatorChallenges/SmoothPoincare.json)，该配置关闭 nanoda。|
|Anthropic|[formal-math 6bb031d7](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/README.md)比缓存 487d5598 多两次提交，均在 12 月 2 日。12 月 3 日[定向扫描](../../2026-12-03/innovation-strata/SOURCES.md)已读到。Claude 内部研究模型发现、写稿及形式化，研究人员核读并协助修订。[命题](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/Statement.lean#L19-L37)是存在有界复线性算子，只有平凡闭不变子空间。|一般有界算子无法替换正自伴转移。[路线差异 R3](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/DEVIATIONS.md#L32-L40)利用紧性取统一常数，应用时须重验集合及维度。费马仓仍是 6e837e75。[官方研究页](https://www.anthropic.com/research)可见 12 月 9 日条目。|
|Google DeepMind|[Superhuman cec5818b](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/cohen_lenstra/README.md)比缓存 9b620a92 多两次提交，均在 12 月 3 日。Cogentic 与 Carlo Pagano 合作研究二次域类群挠元，文中注明 Lean 源码待放出。另一笔更新[链接 LEAP](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/leap/README.md#L12-L36)。[AlphaProof Nexus](https://github.com/google-deepmind/alphaproof-nexus-results/blob/0647711a71183c1ea492ad60860776617ce1ea88/README.md#L22-L30)仍为 0647711a。|[官方发布页](https://deepmind.google/blog/)可见 12 月 10 日文章。formal-conjectures 补查至 800b41d3，本周以 Yang-Mills 查提交未命中。沿用 LEAP 的分解核查，把原场尾界、权代价、物理态识别分作三个问题。只有前两项在本轮得到直接结论。|
|独立实现|Gaugefields.jl 保持 556d63fd。SDPB 从 d1877a06 到 ce8bf66c 的三笔提交只有 [Experimental.md](https://github.com/davidsd/sdpb/blob/ce8bf66cc814e81ca71740b692b23b9d388ef55e/docs/Experimental.md#L1-L11) 一个文件改变。|实验分支介绍要求独立检验已知答案。没有据此更换求解器或接受新数值界。|

## 对公开证明主张和几何作反查

GitHub 以推送日期 12 月 4–10 日筛选三组仓名及描述，分别命中 20、2、3 个仓，去重后 24 个。包含派生仓，推送日期也可晚于默认分支提交日。候选清单与选中原文件见 [sources.json](sources.json)。以下结论仅涉及列出的文件和命题。

* [12 月 9 日 YM‑248 原稿](https://github.com/lluiseriksson/ym-su2-exact-single-trace-bootstrap/blob/7efba645f247faad04c0f50562950310b1582d9a/paper/ym248_su2_exact_bootstrap.tex#L524-L575)针对标准偶周期 \(L\ge12\) 的短路径 Gram 与坐标轴反射矩阵。[程序](https://github.com/lluiseriksson/ym-su2-exact-single-trace-bootstrap/blob/7efba645f247faad04c0f50562950310b1582d9a/src/certify_ym248.py#L330-L373)明确去掉两类对角反射约束。该仓研究面均值与自由能，不能把表中有限耦合区间当作谱隙。普通 \(L=2m\) 方环面换轴 \(\theta\) 在 \(x_1-x_2=m\) 上平移 \((m,m)\)。取这张墙内 \(34\) 面半迹 \(B\)，\(F=B(x)-B(\theta x)\) 满足 \(\theta F=-F\)。单位场上仅把 \(x\) 处一条 3 向边改成 \(-I\)，得 \(F\theta F=-4\)。连续性与满支撑给严格负期望。这只否定容许整个对跖边界的闭半格对角反射正性。[第 33 轮式 (6)](../../2026-12-04/lag33-physics/README.md)已有更强的零切向动量版本。此项独立核对不影响坐标轴正性、换轴对称的奇偶扇区或另行旋转的绕接几何。
* [12 月 10 日一边局域响应](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/53f1b75c022716f03579af933a87be9b22c8570a/Wilson-Temporal-Pair-Conditional-Obstruction-2026-12-10.md#L7-L36)在给定其余原链接时证成横向上界 \(8(6-r)/3\) 及其尖锐性。只假定六条路径和的模长 \(r\) 远离零，仍有条件曲率随 \(\beta\) 线性增长的构形。本轮[原格加权判据与反例](RESPONSE.md)补上任意正权时的充分条件和局限。
* [一项统一闭合声明的实现](https://github.com/umpolungfish/yang-mills-lean4/blob/e0ff1fe2f5eb34238c4206494a05287710c667db/Imscribing/YangMills/SUClosure.lean#L2110-L2134)把尺度取成格点隙，使用 `iidProbeFamily`。[探针定义](https://github.com/umpolungfish/yang-mills-lean4/blob/e0ff1fe2f5eb34238c4206494a05287710c667db/Imscribing/YangMills/IIDSchwingerFromWilson.lean#L48-L80)把目标整词值赋予一个位置，其余因子为一，乘积逐构形已固定。[极限处](https://github.com/umpolungfish/yang-mills-lean4/blob/e0ff1fe2f5eb34238c4206494a05287710c667db/Imscribing/YangMills/SUClosure.lean#L2389-L2404)直接使用这个恒等式。把所有链接改作单位阵也会得到同一乘积，无法据此识别固定的非平凡 Wilson 局域源及物理尺度。
* [另一项总定理的参数表](https://github.com/FujoJTOP/yang-mills-mass-gap/blob/4b57d1ff555a709dfe68b413404cf73c5a38b81e/lean/Pillar2/ClayYangMillsAllSimpleGroupsMaster.lean#L64-L121)显式接收 `hstep`、`hbase`、`hpull`、`hlim_gap`、`hCov_base` 及 `hCov_step`。[伴随文件](https://github.com/FujoJTOP/yang-mills-mass-gap/blob/4b57d1ff555a709dfe68b413404cf73c5a38b81e/lean/Pillar2/UnconditionalNonPerturbativeClosure.lean#L146-L201)区分粗观测量推前与细格提升。要用于本项目还须将这些输入逐一接到同一 Wilson 族的稠密局域词，所读声明自身不给这一步。

## arXiv 与原始测量

[hep-lat](https://arxiv.org/list/hep-lat/recent?show=2000) 和 [math-ph](https://arxiv.org/list/math-ph/recent?show=2000) 原始 recent 页在 12 月 4、7、8、9、10 日分别列出 \(9,6,10,6,4\) 和 \(42,38,90,46,28\) 条新稿及交叉公告。共有 279 行，重合编号 2612.11890，去重后 **278 篇**。这是题名筛查范围，13 份原文定向检查，未声称覆盖每篇全文或所有替换稿。12 月 10 日公告对应的最新入选 v1 投稿为 12 月 9 日。滚动网页会变化，编号以 [sources.json](sources.json) 为准。另核了 INSPIRE [3237386](https://inspirehep.net/literature/3237386) 与 arXiv:2612.04614 的同一性。

### 把新论文的拆圆检验放回四维原格

Liang、Gui、Shi 的 [2612.07172v1，式 (1)、(5)–(7) 和图 2](https://arxiv.org/html/2612.07172v1) 于 12 月 4 日投稿、7 日公告。在 \(2+1\) 维 \(SU(2)\) 上训练可逆映射，沿拆缝前后共同的规范变换等变，权重保留 Jacobian。其 \(L=4,\beta=2\) 的 25 个拆法在独立测试中的权重有效样本比例为 47.3%–58.9%。等分时 \(R_{16}(8)=Z_8^2/Z_{16}=1/u_8\)。该恒等式适用四维原热梯，数值性能不能外推。

取[先前的 16 条热梯](../../2026-12-04/measure44/purity-design.json)，普通纯 \(SU(2)\) 的空间盒 \(4^3\)、\(\beta=2.299188\)，每梯 1,024 行、33 个窗口。按[原观测器](../../../../scalar/mixed_paired_sewn.cpp#L77-L78)，在扩充了未激活 Haar 边的公共空间中，窗口 \(i\) 的分数为 \(s_i=\beta(S_{\rm crossed}-S_{\rm direct})\)，这里 \(S\) 为半迹和，\(i=0\) 代表两个短圆，\(i=32\) 代表一个长圆。取恒等映射，\(i\to j\) 的对数权为 \((j-i)s_i/32\)。本次对照没有训练流，也没有套用论文的链接映射。令 \(M=16384,\ {\rm ESS}=(\sum w)^2/\sum w^2\)。

|方向|直接 \(\log\bar w\)|直接 ESS 数|最大权重占比|32 个单步中最小 ESS/M|单步 \(\log\bar w\) 之和|
|---|---:|---:|---:|---:|---:|
|长圆拆开 \(32\to0\)|−438.38263|1.00447|99.7772%|27.9195%|+0.46192|
|短圆缝合 \(0\to32\)|−421.38958|1.00000004|99.999998%|27.1317%|−0.41347|

直接估计的两个方向都给巨大负数，违反总体互逆要求。甚至 \(R_{16}(8)\ge1\) 可由正转移的本征值求和直接推出。分段双向对数和仍差约 \(0.04845\)，不将其当作新的纯度区间。权重 ESS 只描述这些样本的权重集中度，没有校正链相关和未观测的大权重。原有[平衡性及短梯检查](../../2026-12-04/measure44/upstream.py)不因本轮诊断而放宽。若再检验局域三边路径映射，应独立保留两方向的留出样本、Jacobian、对数互逆偏差和逐梯往返数。

### Fisher 零点与局域谱的反向检验

Meurice [2612.06189v1，式 (8)–(11)](https://arxiv.org/html/2612.06189v1) 于 12 月 3 日投稿、4 日公告。文中给出张量重整化路线、二维 \(O(3)\) 的强耦合例及四维复耦合零点的数值观察。仅由正转移和无源配分零点不逼近正实轴，不能推出物理谱隙。以下对照检验这一步，未要求该模型服从 Wilson 作用。

取 \(n\) 个独立二态变量，均匀乘积律，\(b>-1\)，每个时间步长为 \(a>0\)。第 \(k\) 个转移在常量和符号方向的本征值为 \(1,q_k=e^{-a(1+b)2^{-k}}\)。核的对角元、非对角元分别为 \((1+q_k)/2,(1-q_k)/2\)，严格正且自伴。时长 \(D=Na\) 的配分为 \(\prod_{k\le n}(1+e^{-D(1+b)2^{-k}})\)，所有复零点实部恒为 \(-1\)。固定有界乘法源 \(F=\sum_{k\ge1}2^{-k}\sigma_k\) 用前 \(n\) 项逼近，它可以放在单个含多种内部自由度的位置。有限热迹配对为
\[
 \sum_{k\le n}4^{-k}\,
 \frac{e^{-tE_k}+e^{-(D-t)E_k}}{1+e^{-DE_k}},\qquad E_k=(1+b)2^{-k}.
\]
先取 \(n\to\infty\) 再取 \(D\to\infty\)，有界收敛给 \(C(t)=\sum_{k\ge1}4^{-k}e^{-tE_k}\)。在无限积 \(L^2\) 的有限子集 Walsh 基中，只有空集的能量为零，真空唯一。\(C(2^m/(1+b))\ge4^{-m}/e\) 排除正指数衰减。这个对照保留正转移和真空唯一性，未构造四维规范场，也不反驳需要额外动力学输入的重整化方案。

### 其余筛选与版本

* DeGrand [2612.04614v1，式 (13)–(15)](https://arxiv.org/html/2612.04614v1) 将相关误差写入半正定约束。可用于同源矩的误差核查，注意二次型是半径的平方，未控制连续极限。另见 [2612.04551v1，定理 2.2–2.3](https://arxiv.org/html/2612.04551v1)，其谱隙属于并行回火采样链。温度序列假设需要重验，不能替代物理转移谱。
* [2612.06813v1，假设 1 与定理 1](https://arxiv.org/html/2612.06813v1)从一致正的谐振势矩阵谱底及幂次尾推协方差尾。[2612.09592v1，定理 1](https://arxiv.org/html/2612.09592v1)处理标量四次格的扰动传播。[2612.13803v1，结果 3](https://arxiv.org/html/2612.13803v1)处理一维平移不变长程系统。这些结论没有给四维普通 Wilson 的无隙先验下的指数界。
* [2612.04479v1，§2](https://arxiv.org/pdf/2612.04479v1#page=4)用交错费米子及截断胶子，[2612.14785v1，§9](https://arxiv.org/html/2612.14785v1)用大 \(N\) 扭曲约化，[2612.15406v1](https://arxiv.org/html/2612.15406v1)为一阶形式下的屏蔽微扰展开。其余 [2612.06428v1，§3](https://arxiv.org/pdf/2612.06428v1) 的 \(CP^{N-1}\) 模拟、[2612.06426v1](https://arxiv.org/pdf/2612.06426v1) 的自对偶代数、[2612.12776v1](https://arxiv.org/pdf/2612.12776v1) 的经典周期瞬子各有不同作用或对象。
* 替换记录中 [2510.06704v3，附录 B](https://arxiv.org/html/2510.06704v3) 在 12 月 8 日的增补解释矩阵积分配对系数表示的冗余。另查 [2612.00849v1，定理 1–2](https://arxiv.org/html/2612.00849v1) 仍固定两紧方向的格点数并带磁通，[2611.39042v1，定理 1.2](https://arxiv.org/html/2611.39042v1) 在四维仍要求四个非配对取向 \(N^2\beta_r\) 小，[2612.00046](https://arxiv.org/abs/2612.00046) 作者版本记录仍仅 v1。这三条均未见本周修订。

## 复算

从项目根运行下列命令，Python 3.10 以上，仅用标准库，不联网，默认不写文件。第一条使用本目录的来源清单和 66 行权重摘要，第二条从原梯压缩包独立重建摘要。需要逐篇校验时加 `--pdf-dir 目录`，文件名如 `2612.07172v1.pdf`。仅显式传入 `--refresh` 和 `--archive` 才重写 `weights.csv`。

~~~sh
python3 -B math_tools/handoffs/2026-12-10/survey50/check.py
python3 -B math_tools/handoffs/2026-12-10/survey50/check.py --archive math_tools/handoffs/2026-12-04/measure44/purity-ladders.zip
~~~

权重摘要按方向记录对数权最大值 \(c\)、\(\sum e^{\ell_i-c}\)、\(\sum e^{2(\ell_i-c)}\)。原梯 SHA-256 为 `81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697`。检查程序还核对六条路径的抵消构形、对数代价常数、对角反射的负例及一至六个二态变量热迹的有理数恒等式。外部论文的正确性、解析不等式的一般证明或物理低能态识别，均不能仅由有限程序检查成立。
