# 来源与核对

2026 年 12 月 14 日。第 102 轮主卷。先按原格正律给定空间场，再取时间键的两份真条件样本。
全卷不要求复现外部论文的物理结论。

## 外部对照

* Michael Grady 的 [Is SU(2) lattice gauge theory a spin glass?](https://arxiv.org/pdf/0907.4102#page=5)
  第 3–6 页固定横向边，对第四方向边做双副本模拟，再读两份四元数自旋的内积之和。
  固定全部空间片后，不同时间连接层条件独立。单层只读相邻两片，故本轮所用
  \(V^{-1}\sum s_x\) 是相应双副本量按空间体积归一后的真条件版本。
  本轮没有从其有限模拟读出临界点、混合时间或热力学相。
  [四元数卷 (1)](../physical-relative102/README.md) 先给每一对的真期望，
  再按空间平均给平方重叠。中心对称保证带符号的一阶均值仍为零。
* OpenAI [二维 O(4) 手稿 §3](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf#page=12)
  的预备混合涉及旋转及局部可观测量。在真实时间层条件化后两边均有固定的平行运输，
  单层三维自由核的有限回返给出了不同的统计问题。这里具体用
  \(\mathrm{ad}\) 交织、相对旋转的两个得分、原磁面的三个以上方向。
  [第 101 轮](../physical-reference101/SOURCES.md) 已核对该 PDF 的版本，
  [第 99 轮](../physical-holonomy99/ROTATION.md) 给原单层的系数障碍。
  本轮没有使用二维自旋衰减作为四维上端。
* [分析侧固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic)
  的 PACKET (P4) 在原树顺序中为三角 Haar 换元，(P5) 要重算新树。
  保持旧速度作逆序还原时每个已读前缀已知，故逆变换存在；
  在概率估计里应用的是固定平移参数的换元，
  不能把随构型拟合的速度也视为 Haar 无费用。
  [NECESSARY §3](NECESSARY.md) 显式支付标架的导数，
  [自适应版 §3](../physical-readtest102/README.md) 则先固定查询记录。
  与 BRACKET 的反向对照一致，三色局部叉积不区分动力学。
* 本轮重读项目工具的两日来源缓存。OpenAI 数学仓最新纳入
  [12 月 12 日合并](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1)，
  此前公开核验仓等所跟踪的九源无改动标记。12 项近期论文列表与
  [第 99 轮来源表](../physical-holonomy99/SOURCES.md) 去重。
  这些记录没有提供本轮所需的冷端压力界。没有借用未公开模型的内部结果。

## 本地依赖

1. [第 69 轮 TRANSFER §2](../../2026-12-12/variance69/TRANSFER.md) 的原面指数矩
   和 [CASIMIR §1](../../2026-12-12/variance69/CASIMIR.md) 的固定曲率模板极限。
   单次条件重抽仍是一份完整平衡真场，**两次重抽的联合不是两个独立真圆**。
   (14) 的力相减可保留同一过去。固定模板极限只在固定路径下使用，再按可和尾取极限。
   (17) 仅需第一项。[ORDER](../physical-relative102/ORDER.md) 的均方阶上端也可独立于高斯模板。
2. [第 99 轮标架](../physical-holonomy99/FRAME.md) 的二幂插值及
   [小环加强](../physical-holonomy99/CROSS.md)，[第 66 轮](../../2026-12-12/spatial-maxwell66/SECTORS.md)
   的有序端点等型压缩。用于自适应版本时按总阶截取张量类型，
   不同臂同号复制仍给真实 Gauss 迹。逐点选场后才套固定方向的矩界会漏掉选点费用。
3. [原热表示及逐相条件](../physical-roofaudit100/BRIDGE.md)、
   [指定十月构造](../../2026-12-12/physical-rg83/INPUT.md)、
   [压强](../../2026-12-12/physical-thermal85/PRESSURE.md)、
   [有序根](../../2026-12-12/physical-thermal85/ROOTS.md)。
   这一组只用于普通冷端判据及物理尺度解释。
   对每个固定形状、固定有限前缀，先在相同裸参数上取加细与原提取。
   不给逐相的热上界任意改相，不把增长的离散样本直接塞进第二层实表。
   沿用 [第 101 轮十月文件指纹](../physical-reference101/sources.sha256)，
   本轮未重编整个 Lean 工程。纸面推导与测试均未整体形式化。

## 交叉核验范围

* [条件得分耦合](COUPLE.md) 用连续方程和固定两片的最短对数。
  [独立复核与加强](../physical-lawtest102/README.md) 再核了秩亏速度、
  非零荷、增长矩形与三维割。式 (P) 使用同一电核的高斯表示，
  (Q) 先由带荷正谱对长边外推，再由端路换回保留两对角自能。
  (F) 将中心翻转分成局部失配和非平凡截面，允许固定端点而不要求整盒无坏面。
* [两片估计器](ONCE.md) 的 \(c_{ij}^k\) 用左乘生成的微分标架，
  与李代数自身结构常数差一个负号。已附[一次差分审计](../physical-onceaudit102/README.md)。
  [双频带](../physical-orient102/README.md) 的 (5) 用真正时间柱拉回，
  \(O(r\epsilon)\) 系数误差乘原线性面；(19) 的边界列和是从边界格出发的
  一维半线生存概率之和，代价 \(\sqrt a\) 乘跨界边平方和，没有把盒外截断当常数。
* [热倾斜](../physical-tilt102/README.md) 的双片弧长必须扣去标记的一步，
  [方向反例](../physical-thermtest102/README.md) 保留了长方体及同样的三只时间圆。
  原形状判据的上游路径没有按此处重证。所有复算的范围见各卷的脚本及
  [旧场回溯](REPLAY.md)。
