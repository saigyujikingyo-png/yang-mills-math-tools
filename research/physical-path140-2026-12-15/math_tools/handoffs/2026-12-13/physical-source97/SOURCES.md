# 第 97 轮原作核对与可移植步骤

2026 年 12 月 13 日 UTC。本轮复用同日的公共源扫描。
项目记录中的十月工程公开核验仓为 19:24，arXiv 数学物理和格点为 19:25，
INSPIRE、OpenAI、Anthropic 和 Google DeepMind 的定时源记录为 07:24。
下列按本题另核了正文和指定版本。没有把扫描时间写成论文发布时间，
没有根据检索结果的先后认定优先权。
本卷各页给出所用数学步骤的独立推导，复算统一从 [check.py](check.py) 进入。

## 1　固定对象和模型数学材料

* 十月工程固定于 3456e5e75cf8d4cd558955a5c7638fba2d68f464。
  [紧矩阵群和表示](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L19-L30)、
  [单面价格](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L117)
  及[积 Haar 与归一](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L82)
  给 (24)、(32) 的对象。删掉电、磁面权中的常数不改变概率。
  绕圈另用非零李代数及固定表示，(39) 另取 \(SU(2)\) 基本表示。
  分别用四点核的两种符号和四组非交换四元数检验相关局部计算。
  这里没有独立编译或认证整个 Lean 工程。
* OpenAI 的[公开数学集说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/README.md)
  将材料定位为内部模型产生、核验程度各异的研究稿。
  22:01 复查的[固定提交](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1)
  时间为 12 月 12 日 17:28 UTC。11 月 24 日
  [欧氏张量价格原稿](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L1-L75)
  以 Hilbert 空间的放置、局部线性映射及谱点来区分一份共同标号和独立连线。
  这里把共同标号限定成非负概率混合中的同一份索引。两个空弧可以形成联合标号，
  但不能先假设两弧独立。最小复核为 (27)–(28) 的不对易三态表。
* OpenAI 12 月 11 日
  [Arithmetic tensor geometry 的双误差定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L268)
  使用平面放置、共享指标积、二进有理网格、整除误差和相对 Frobenius 误差。
  总变差小不能直接提供这些输入。检验例为 \(n^2\) 格均匀表加权 \(1-\delta\)，
  再把 \(\delta\) 放到一格。总变差至多 \(\delta\)，相对 Frobenius 误差是
  \(\delta\sqrt{n^2-1}\)。同日
  [Adelic comparison 的同时选择步骤](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L230-L271)
  在数域嵌入及高度约束下同时处理多个测试。
  独立改写为 [FLOOR §6](FLOOR.md) 的同一字典对有限多组测试，
  并区分同时通过与路径联合律正确。没有使用数域结论作概率上界。
* Anthropic 12 月 8 日[官方研究说明](https://www.anthropic.com/research/claude-black-hole-physics)
  叙述候选搜索、数值图样、独立复算和由球堆积到模自举的迁移，
  并说明证明一侧借鉴 [OpenAI 先前的工作](https://cdn.openai.com/pdf/ten-proofs-oai.pdf)。
  技术来源采用署名 Claude (Anthropic) 的 11 月原稿
  [The spinless modular bootstrap at large central charge，附录 (A.14)](https://hexagonmath.org/pdf/2611.00174v1#page=70)。
  其对象是二维共形场的模自举和复维数上的次调和障碍。
  本卷只借助方法线索，在 (11)–(15) 从真实规变平均的全纯向量出发，
  以复对角的次调和性和周期平均控制逐点对数的符号。
  [INDEX](INDEX.md) 另给零点与有限负指数的不相容性。
  官方关于分工和形式化的说法属官方叙述，本卷没重跑其形式化，
  也未把那里的谱阈值或超对称理论引入 Wilson 律。
* Google DeepMind [AlphaEvolve 团队方法回顾](https://deepmind.google/blog/alphaevolve-impact/)
  只用于区分候选搜索和独立验收。这里真正使用的指数核分离公式可对照
  Krzysztof Choromanski 等的[论文第 4 页引理 1](https://arxiv.org/pdf/2009.14794#page=4)
  及 [Google Research 原始条目](https://research.google/pubs/rethinking-attention-with-performers/)。
  其基本恒等式给指数点积的正高斯特征。目标是注意力核，
  没有给归一 Wilson 整表的近似非负秩。
  (2) 把真场加噪的输出边缘用作等权标号律，(56) 则按提议分布抽样并重新赋权。
  可用任意正三态转移检查漏掉归一项时的单侧偏差。

## 2　共同信息、矩形与软覆盖

* Mark Braverman、Anup Rao 的
  [Information Equals Amortized Communication](https://arxiv.org/pdf/1106.3595#page=1)
  处理中间消息模拟和独立输入的摊销通信。
  Siddharth Iyer、Anup Rao 的
  [XOR Lemmas for Communication via Marginal Information，定义 2](https://homes.cs.washington.edu/~anuprao/pubs/xor_lemma.pdf#page=5)
  明确了相对于一般输入律的矩形加权。
  若参考输入律已经相关，条件于矩形后两端通常仍相关。
  因而 (16) 固定用两份独立真边缘，似然门槛只计验收损失。
  任意严格正且相关的二元表取全矩形就能检出这个区别。
* Gillat Kol、Shay Moran、Amir Shpilka、Amir Yehudayoff
  的[近似非负秩与光滑矩形界](https://www.cs.tau.ac.il/~shpilka/publications/KMSY2-14.pdf#page=7)
  对布尔矩阵使用逐项最大误差，原定义见第 7 页。
  Gábor Braun、Rahul Jain、Troy Lee、Sebastian Pokutta
  的[第三次修订版定理 4.1](https://eccc.weizmann.ac.il/report/2013/158/revision/3/download/#page=9)
  处理重复张量的摊销对数非负秩和小一范扰动。
  两者均不直接给一只非独立原圆的总变差界。
  (17)–(20) 对每一张表给显式误差，(21)–(23) 的交集表检验省去似然后的二次损失。
* Lei Yu、Vincent Y. F. Tan 的[原稿定理 2](https://arxiv.org/pdf/1709.02168v3#page=4)
  对固定离散源的重复合成给出总变差强逆结论。
  作者后来[正式更正](https://arxiv.org/pdf/1810.02534v2#page=1)
  指出原定理 1 在 \(0<s\le1\) 的 Rényi 可达性证明中式 (79) 有误。
  本卷不依赖有误的可达性结论。相关随体积变化时不用固定源结论交换极限。
* Paul Cuff [Distributed Channel Synthesis，定理 VII.1](https://arxiv.org/pdf/1208.4415#page=16)
  已给一般源与信道软覆盖上界，式 (102)–(105) 与 (3) 右端直接相关。
  (3) 在此按密度重证，上下端同用一次真实联合律。
  左端只约束独立抽标号所得的平均误差。对任意分量的下界另由 (17)、(47)、(51) 给出。
* Roberto Bruno、Ugo Vaccaro 的 [2026 年 11 月预印本](https://eccc.weizmann.ac.il/report/2026/341/download/#page=18)
  定理 1 对一般有限表的 Wyner 共同信息计算给出困难性论证，
  使用具有特殊零支撑的布尔矩阵归约。
  这里据此区分字典存在与构造复杂度。没有把一般表的困难性转称为
  严格正 Wilson 表上的复杂度定理，也没有借用其结论作秩下端。

## 3　从逆输运、热流和连通展开引入的工具

* Arnaud Dupuy、Alfred Galichon、Yifei Sun 的
  [低秩匹配矩阵原稿，式 (12)–(13)](https://arxiv.org/pdf/1612.09585#page=11)
  对固定边缘、给定特征的逆熵正则输运施加核范数惩罚。
  (40)–(44) 采用两侧全部零均值二范函数，并把熵差的斜率和切线截距
  转成一次正混合的费用与总变差。最小正反例见 (46) 的多尺度二元积。
* Erixhen Sula、Michael Gastpar [高斯共同信息，定理 7–8](https://arxiv.org/pdf/1912.07083v2#page=8)
  通过典型相关处理放松条件独立的高斯向量。
  总变差重合律不再是高斯，(48) 因而改用一般密度上的热流熵比较，
  方法对照 Eric Carlen、Dario Cordero-Erausquin
  [第 3 节的投影 Fisher 信息及热流证明](https://arxiv.org/pdf/0710.0870v2#page=13)。
  (47) 有限模态的任意误差界接到 (49) 的两条完整带。
  直接用原圆协方差和精度矩阵两种算法核验等宽消去及异宽上端。
* Roberto Fernández、Aldo Procacci
  [树图展开第 4 节](https://arxiv.org/pdf/math-ph/0605041#page=10)
  说明抽根、树图与不动点估计的联系。
  Rajan Gupta [格点讲义第 14 节](https://arxiv.org/pdf/hep-lat/9807028#page=90)
  给出胶球强耦合计算的最小四面管图景。
  (32)–(39) 另作按内部边计数、逐点对数的迹范数估计及
  \(SU(2)\) 基本表示正交积分。没有把一般 \(N\) 的字符系数代进二维基本表示。
  复算用五顶点全部图、五格周期空间的所有四圈和八点四元数积分。
* Karl-Hermann Neeb [On Analytic Vectors，定理 5.1](https://www.numdam.org/item/10.5802/aif.2660.pdf#page=21)
  给 Hilbert 值映射与解析 Gram 的局部关系。
  (58) 后从有限个负方向出发，沿每一步的局部负基改变 Hilbert 范数，
  在遇见远处非对角零点前保持共同延拓半径。
  这个附加论证单独列出，不能由无限多个同号傅里叶系数直接得到无限谱指数。
* J.-R. Chazottes、P. Collet、F. Redig
  [格点 Gibbs 集中估计第 5.1 节](https://arxiv.org/pdf/1610.06502v4#page=14)
  说明 Dobrushin 区间中的高斯集中原理。
  [Katalin Marton 的依赖变量输运论证](https://arxiv.org/pdf/math/0410168#page=6)
  和 Daniel Paulin 的 [Marton 耦合定义 2.1](https://arxiv.org/pdf/1212.2015#page=6)
  提供逐坐标失配控制的背景。
  本卷在 (66)–(67) 对有限紧群边变量给出单边条件律和更新耦合，
  (76)–(77) 则在两个原圆之间分别耦合各自的低信息倾斜，
  通过失配概率向量的二范数控制临界点积。
  复算用一条非独立三边参考链作逐步精确检查。
  (78)–(80) 的直管计数仍只用 [TUBE](TUBE.md) 的合格面集条件，
  这是将固定格步真场结果移到增长格步的独立推导。
