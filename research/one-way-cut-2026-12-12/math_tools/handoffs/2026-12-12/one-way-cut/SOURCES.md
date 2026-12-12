# 来源与可移用方法

本轮仅把能接入具体公式、或能防止一种误判的资料列入清单。检索日 2026-12-12。未从外部项目导入代码。预印本的作者声明与本轮核验分开。

## 直接用到的结论和方法

* [Kent，1977，球面 von Mises–Fisher 分布的无限可分性](https://doi.org/10.1112/plms/s3-35.2.359)。[后续文章 Remark 17](https://link.springer.com/article/10.1007/s00362-023-01393-5) 说明通过球 Brown 运动的随机时间得到卷积根。[GROUPS (78)](GROUPS.md) 沿主控提示给一个独立的触边推导。对任意矩阵紧群要保留环境球积分。若用固定截断，逐点正性须另付。
* [Bayer 与 Teichmann，Tchakaloff 正求积](https://arxiv.org/abs/math/0502473)。用于一般表示有限球表的节点数界。SU(2) 用显式 [SPHERE](SPHERE.md) 角表，阶数与整表误差分别核验。
* [van Opheusden、Acerbi 与 Ma，2020，逆二项抽样](https://doi.org/10.1371/journal.pcbi.1008483) 及 [维护中的 IBS 实现](https://github.com/acerbilab/ibs)。原 [lacerbi/ibs](https://github.com/lacerbi/ibs) 已指向该库。这里只移用首次匹配的调和和，增加按真实历史平均的位成本及截断偏差。若不能输出精确条件样本，[ESTIMATE (54)](ESTIMATE.md) 改用给定真实外样本后的正反扫。
* [Reid 与 Williamson，二元试验的风险与散度](https://arxiv.org/abs/0901.0356)。提供跨先验比较的背景。[FAIR](FAIR.md) 自行推导涉及两条短圆和一条长圆的特定锐界。
* [Austin，多元相关与乘积混合](https://arxiv.org/abs/1809.10272) 第 4 节。可用双总相关量记录读序费用。[WARD (76)](WARD.md) 的固定图分拆在本项目的有限格密度上仅需条件熵链式法则。不能把一个冻结集合的费用直接挪给另一个。

## 近期规范场工作

* [Mihajlovic，SU(2) 谱界与真空集中](https://arxiv.org/abs/2611.11534)。作者摘要将电表示硬截断、遗漏表示及非零重整化状态分列，明确保留连续体问题。对照本轮 (39) 的用法，四个被替换层的热迹误差不能移给全步替换的近似算子。
* [Bao，禁闭与译码](https://arxiv.org/abs/2608.02452)。摘要区分整体逻辑扇区与局部传播。对本轮有用的检查是把中心翻号 (57) 只用于权重矩，避免把它解释为某个局域真空激发的消失。
* [有关 SU(2) 典型态互信息的二维研究](https://arxiv.org/abs/2606.27402)。其系综和空间维数均与普通四维 Wilson 真实圆不同，未采用其互信息基线。
* [Faizal 与 Shabir 的反射正构造预印本](https://arxiv.org/abs/2606.19362) 声称统一连续隙。本轮仅筛阅主张，未确认其弱耦合入口、尺度误差求和与本项目指定相的对应，未把该结论当作输入。

## 可复用的研究组织方式

[OpenAI 的十项数学与理论计算结果](https://openai.com/index/ten-advances-in-mathematics/) 同时给出整理后的论证和公开过程说明。[Anthropic 的 ζ 函数研究报告](https://www.anthropic.com/research/riemann-zeta) 介绍从邻近问题出发、数值搜索、独立复证和反例检查。这里只使用公开材料可观察的研究流程。没有访问未公开模型的内部注意力状态。

本轮将这个流程落实为三项互相独立的检查。

1. 用球面正根与 Poisson 正根分别推回电核，晶格的真实标记律用非交换八元群枚举。正算子、逐点正核、条件抽样三项分别验算。
2. 原场改权只动两个对径位置。独立比较同一位置的旋转重复、四次闭合、有限表磁权及全时间错误取幂。未把随机小样本与解析热迹端点拼接。
3. 从条件取样成功转向检查条件上端本身能否过线。由冻结外部的不可约费用、Ward 校正与有向反例，排除若干精度增加也无法解决的布局。

另对照 [Léonard 的 Schrödinger 桥综述](https://arxiv.org/abs/1308.0215) 和 [扩散桥实现](https://github.com/JTT94/diffusion_schrodinger_bridge)。两端重生后必须按各自真实桥密度取样。拟合的近似桥须另有分母和误差。[SU(2) 热浴参考仓库](https://github.com/AIdevsmartdata/su2-heatbath-gpu) 用于检查先后取样的工程布局。此包的球采样直接按条件密度独立编写。三个实现的 README 文件 blob 分别记录如下，均只作来源定位。

|仓库|核读的 README blob|
|---|---|
|acerbilab/ibs|46c091e80a1b5c641856ee2328b8c9491c3c96ae|
|JTT94/diffusion_schrodinger_bridge|e9e2ef3795fbf5e04d50185be2b60371c8e85813|
|AIdevsmartdata/su2-heatbath-gpu|5f074f7082512d4a828c5bc36cdf7661ea083a9b|

## 项目输入

[主控同一热圆三张片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1ca7b6965f600d9870af1022d671d561d8373f6a/research/conditional-layer63-2026-12-12) 和 [工具侧按数量换接](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f567c8e15846298d44bd451ec648a16f24fa8676/research/count-sewing-2026-12-12) 是起点。[INPUTS.txt](INPUTS.txt) 仅列本地审阅时五件的散列，不能代替公开版本。主控之后直接提供的独立旋转、六钉直接表、单根试律、完整两片 Ward 和配对计数，在相应章节注明。分析侧负责分拆、增强和对照。外部近期工作没有给本包尚缺的真实前缀总费用上端。

## 第 64 轮追加核对

* [主控空间报告 92a06300](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12) 用于 [TRACE64](TRACE64.md) 的四轴、正求积和全片投影。固定周期的 \(9/\lambda_G\) 与两票桥来自其后的直接交流。[BRIDGE64](BRIDGE64.md) 中的按实际长度、表示迹修正和 [SCHEDULE](SCHEDULE.md) 的变次核对照在此独立写出。
* [Chirikjian，幺模李群上的信息不等式](https://arxiv.org/abs/0906.0330) 提供用左右导数处理群卷积的对照。[紧李群的局部 Weyl 公式](https://arxiv.org/abs/2210.00311) 用于核查计数阶。本包 (96) 直接从真实六钉得分出发，(97) 只需要通常的全局计数上界。
* [Gao，顺序投影的量子并集界](https://arxiv.org/abs/1410.5688) 提醒逐步支付投影的扰动。这里同时保留两端特征向量并另行证明 (102)、(106)–(110)。[Rahimi 与 Recht 的随机 Fourier 特征](https://papers.nips.cc/paper/2007/hash/013a006f03dbc5392effeb8f18fda755-Abstract.html) 用作 (91)、(104) 的方法对照。核特征和一位哈希不直接给出 Wilson 热压上界。
