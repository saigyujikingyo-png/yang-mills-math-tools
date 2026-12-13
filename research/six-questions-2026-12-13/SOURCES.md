# 从外部数学成果到本轮可重复的检验

## 扫描范围

2026 年 12 月 13 日。按项目 48 小时规则复用 [11 个公开源的候选表](scan.json)，并直接复查 OpenAI 与 Anthropic 的 GitHub 提交。按 arXiv 号、Git 提交、其余按来源页链接合并后有 89 个入口。INSPIRE 号与 arXiv 号未强制作关联，条数是检索入口数。缓存中 OpenAI 还停在 12 月 4 日，已在 updates 单列这次直查的 12 月 12 日提交。**只有下列选中的资料参与方法评估**，入表不代表通读、验证或推荐。

## 截图所指的十二篇

[OpenAI 发布记录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026)按 382、383、384 三组收录了 8、3、1 份手稿。[上一轮逐篇提要和原稿链接](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12/METHODS.md)保留了每篇结果的范围及可迁移操作。声明、证明和单独形式化范围详见官方说明 [382](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md)、[383](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/383.md)、[384](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/384.md)。例如 382 里的 Hodge 比较和一般张量界不在列明的形式化范围内。

本轮用到的是公开文稿的组织方法。下表右列为本项目自行推导。没有拿这些数论结论充当 Wilson 假设，也没有读取未公开的内部思维轨迹或注意力参数。

| 公开研究中可复查的动作 | 用在本项目的哪个困难 | 最小检验和失效方式 |
|---|---|---|
| [算术张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)同时追踪同一指标在多处的代价。[单值群和周期](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf)把单点关系传播到整条轨道 | 在 [CYCLE §5](CYCLE.md) 把三种真实周期视为顶点，共用一个顶点的两个矩必须共用同一未知尾质量。通过闭路比值消去首项偏差 | 先查 [第 19 段](cycle-results.json)，再读 [两份独立实现](recheck.py)。若三个顶点各自换了裸参数或极限提取，闭路恒等式丧失。10,750 个终止叶采用共尾估计，未声称它是这些叶的唯一证法 |
| [abc](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/paper.pdf)把剩余例外限制到可枚举范围，[Vojta](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf)和[有效 Zilber–Pink](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/paper.pdf)区别例外机制 | [HEIGHT §2](HEIGHT.md) 接住首两项重合的极端情况，再让其余区间用算术比较。单个低频节点不需要足够灵敏 | 两首项完全相等、第三项为零时，单靠压第二权重无法启动。检查 [CYCLE (C5)–(C7)](CYCLE.md) 的分离与最后一格的独立出口 |
| [Dedekind ζ](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf)把偏离量变成一批带成本的伸缩见证 | [DILATION](DILATION.md) 从实盒系数控制一个复变量。[POLES](POLES.md) 由慢谱强制任意晚有超支实系数 | 试 128 个节点后加联合读数误差。量级 $10^{-81}$ 的容差使这一行很难按通常抽样认证。角度为 $\pi/6$ 的障碍在精确模型中可解析证明 |
| 382 的复及 $p$ 进指数、调节子、超越次数等工作明确分开域、线性关系及剩余维数 | 只在确有有限指数和等表示时采用[此前的严格判零](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12/FINITE.md)。本轮各区间用有理包围 | 相关格点积分没有一般的周期表示。有关奇 ζ 值或 Mumford–Tate 的具体定理目前不作为计算前提 |

## 交叉学法

* [Anthropic 的黑洞与模自举报告](https://www.anthropic.com/research/claude-black-hole-physics)描述过从数值模式转向球堆积方法以界定一个限制。这里借用其试验组织方式。在一个三维小格上同测真实纯度、固定中心分组、交换和合流四种读法。对 [MEETING §4](MEETING.md) 中相同参数的 8 层与 16 层同时检验，可以分清算法漏检与目标不成立。物理模型及证明对象各自独立。
* [Anthropic 费马项目](https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/README.md)给出依赖图、最终命题与公理的分层检查。[形式化仓库](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b)各项目独立固定编译条件。[DeepMind 的 Cohen–Lenstra 项目](https://github.com/google-deepmind/superhuman/blob/40c1a885f5c9a8fee7fd857fce1d661ceb8210d9/cohen_lenstra/README.md)公开源码包与散列。本包分开提供 [依赖图和七字段检查](flywheel.py)、[独立区间核验](recheck.py)和 [Lean 标量](Scalar.lean)。只有最后一项中的 35 个标量命题在 Lean 中检查。
* [Gács–Körner 的共同信息](https://cs-web.bu.edu/faculty/gacs/papers/commoninf.pdf)提供精确共同标签的对照。[Angel–Spinka](https://arxiv.org/abs/1903.00632)给出多个边缘共同耦合的 Poisson 构造。[RACE §2](RACE.md)另证本问题的二步带符号抵消，再套常用的共同 Poisson 点得到分组。[OVERLAP](OVERLAP.md) 和 [RACE](RACE.md) 使用平方亲和损失，不能把最坏行 TV 控制或精确共同标签定理原样搬入。可用 [race.py](race.py) 的 221 个小例检查。

## 针对第 86 轮另作的定向查证

* [Kulikov 定理 1.1](https://arxiv.org/pdf/2203.12349#page=2) 可直接使用。取 Hardy 指数 2 和幂函数，给右半平面中插值代价的实数幂上端。由此在 [EDGE (E4)](EDGE.md) 免去已知节点的参考逆，得到剪切有限窗的明示系数。节点版 (E2) 的证明不需这条外部结果。
* [NIST DLMF 的 Hankel 变换](https://dlmf.nist.gov/10.22#v)和 [Dyda、Kuznetsov、Kwaśnicki 的径向幂函数](https://arxiv.org/abs/1509.08529)提供零阈伸缩的背景。为避免半径平方变量中的二倍因子，[HANKEL](HANKEL.md) 直接由 Laplace 指数族推导等距性，积分阶数通过 Beta 公式传递。没有借用这些资料中的实际谱隙或临界常数。这里列的补充引用单独记录，不并入 89 个入口的计数。

## 近期杨–米尔斯工作筛选

| 来源 | 原对象与可用处 | 仍需付的代价或最小复核 |
|---|---|---|
| [Meurice 的张量重整化群路线](https://arxiv.org/html/2612.06189v1) | 表示求和的收敛、截断和保留对称性。可用来组织 [CELLS](CELLS.md) 的粗表和条件补全 | 在 $2^2$ 空间的 $\mathbb Z_2$ 模型先与 [z2.py](z2.py) 全枚举逐项对比，记录未读尾的相对误差。框架本身不支付四维的统一尾界 |
| [三维紧 U(1) 的 Wilson 面积律](https://arxiv.org/html/2611.38488v1) | 适于核对改变体积时常数是否一致，或用于带插入与无插入分母的对照 | 固定同盒同参数，先问判别函数读的是矩形环还是普通热迹。三维阿贝尔面积律不提供四维全扇区纯度 |
| [各向异性半强耦合](https://arxiv.org/html/2611.39042v1)及[带磁通的弱耦合小环面](https://arxiv.org/abs/2612.00849) | 可以作为局部强控制和扭转正例，分别考察适用的弱轴或保留的中心标签 | 在同一轴交换后核裸参数和扭转。若轴交换改变问题，[CYCLE (C3)](CYCLE.md) 不能用 |
| [Yang–Mills 矩阵积分的自举](https://arxiv.org/abs/2510.06704) | 适于比较截断阶和可行域变化 | 只参考算法视角。大 $N$ 矩阵积分不等于原四维 Wilson 格。先将一组线性投影和整表 Schur 余量分开 |

上述选项按与当前证明的接近程度筛选。源表还收有初筛后未采用的代码与文章。最值得继续的量是同一裸参数下两种端点操作各自的无偏费用，或者同时伸缩时的原作用余项。普通固定格的漂亮单行和模型的公开署名均不能替代它们。
