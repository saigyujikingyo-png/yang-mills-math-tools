# 双磁面满秩响应与同一慢子空间的时间损失

接[第 28 轮原稿](math_tools/handoffs/2026-12-03/ritz-frame/../unfolded-cone/README.md)和[最慢方向](math_tools/handoffs/2026-12-03/ritz-frame/../unfolded-cone/RITZ.md)。**单把试词可以读出每一条本征线，但两条线合在一起仍可出现完全盲的方向。** 本卡给出固定表上的多把独立试词，并把由它们支付的时间损失写成有上下端的原时距矩阵。程序输入、对照与证书均保留完整交叉。

适用对象为普通各向同性四维 SU(2)，固定有限 \(\beta\ge2\)，在偶空间盒先取时间真空，再扩三空间边，任一所得局域聚点。固定表的 Wilson 结论依赖上游的磁面逆矩、接触估计和斜谱锥。本轮独立复核行列式及以下推导，未重新证明上游私边和反射定理。一般正转移的基线可参考 [Lüscher 的格点转移构造](https://bib-pubdb1.desy.de/record/396349?ln=en)。这里用的具体斜谱输入见[本项目的联合谱证明](math_tools/handoffs/2026-12-03/ritz-frame/../mirror-state/SPECTRUM.md)。

## 结果和用法

| 要核的问题 | 本轮结果 | 原稿与计算 |
|---|---|---|
| 首系数能控制到什么程度 | 独立验原 162 组，再构造 162 组恰满足 Ritz 方程的有理谱。单位步长的指数由 \(4n\) 改为 \(2n\) | [首系数](math_tools/handoffs/2026-12-03/ritz-frame/DET.md) · [逐项计算](math_tools/handoffs/2026-12-03/ritz-frame/determinants.py) · [预算](math_tools/handoffs/2026-12-03/ritz-frame/budget.json) |
| 一把词能否用于最慢方向 | 用相同的时空锥给逆时间成本。若原响应保证为 r，则最小时间损失份额至少 \(2r^2/(1+\sqrt{1+2/b^2})\) | [时间成本](math_tools/handoffs/2026-12-03/ritz-frame/ENERGY.md) · [式 (11)](math_tools/handoffs/2026-12-03/ritz-frame/FRAME.md) |
| 多把词能否覆盖同一慢空间 | 对任意固定的互异非负整数表，允许正起点和缺格，用同一双磁面及有限次真正传播像构成满秩表，给最小特征值的严格下端 | [递推和成本 (12)–(14)](math_tools/handoffs/2026-12-03/ritz-frame/FRAME.md) |
| 若试词只能读中央片 | 另一布局采用一对远面和镜像平均，原单面均值提供主项，足够缓冲极大。扣净旧单面线后不保证保留 | [中央布局](math_tools/handoffs/2026-12-03/ritz-frame/BARE.md) |
| 如何判断还需多少时距 | 将锥的非负余量也投影，双侧夹逼真正的逆时间成本，矩阵宽度至多 \(cJ_0/(2m+1)^2\)。还可冻结系数，在新数据上只作线性检验 | [双侧证明 (18)–(21)](math_tools/handoffs/2026-12-03/ritz-frame/SANDWICH.md) · [矩阵读数](math_tools/handoffs/2026-12-03/ritz-frame/sandwich.py) · [冻结验收](math_tools/handoffs/2026-12-03/ritz-frame/frozen.py) |

实际使用时先给同一目标 \(W\)、同一慢子空间 \(S\)、原梯度试词 \(Y=(I-V)Z\)。令 \(T=P^b,\ A=W^*W,\ E=Y^*W,\ K_j=Y^*T^jY,\ J_j=Z^*T^jZ\)。目标分母始终为 \(S^*AS\)。先读 \(S^*E^*K_0^\dagger ES\) 检查空间秩，再读 [式 (20)](math_tools/handoffs/2026-12-03/ritz-frame/SANDWICH.md) 的两端。右侧若仍很低，增加同一批试词的时距也不会越过该上限，可改选内部相对位移或增加试词。两端仍远时先补真时距。只有左侧支付原时间损失。**空间份额与时间损失不能相加。**

## 两组独立对照

1. [三个正谱点](math_tools/handoffs/2026-12-03/ritz-frame/models.json)为 \(1/2,3/4,9/10\)。同一试词 g 对两个最慢方向各自有响应，合在一起的最小空间份额恰为零。追加 \(Pg,P^2g\) 后为一，实际最小一步损失为 \(1/10\)。两臂时距之和给
   \[
    E=\begin{pmatrix}1&0&0\\0&0&27/80\\0&27/80&1161/1600\end{pmatrix}.
   \]
   换成时距绝对差会得到错误的单位阵。只用 [ENERGY (4)](math_tools/handoffs/2026-12-03/ritz-frame/ENERGY.md) 的带符号表，阶数 4、8、16 的下端依次为 .095776266、.090910542、.099377899，未必单调。另一组单点谱的空间份额恒为一，真实损失却可趋零。

2. [六点矩阵对照](math_tools/handoffs/2026-12-03/ritz-frame/sandwich.json)中，两把试词对三列的最小份额为零。在预定的前两列上，用 b=1 且锥有余量的一组，得到下表。分母始终是这两列的完整 Gram，表中列是**指定试词最优时间证书的区间**。此例前两列是预选子空间，不指定为压缩转移的两条最慢本征线。

| m | K 最大时距 | J 最大时距 | 最小份额下端 | 该试词族的上端 |
|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | .06180019 | .53401364 |
| 1 | 2 | 3 | .13808048 | .21717216 |
| 2 | 4 | 5 | .19401086 | .19405450 |
| 3 | 6 | 7 | .19401086 | .19401087 |

m=3 时两成本矩阵按有理数完全相同，末位差来自向外取整。共 24 个矩阵情形，含 b=3、锥等号、零能分量、重复列、奇异旧块和非零交叉。另有 [8 次冻结读数](math_tools/handoffs/2026-12-03/ritz-frame/frozen.json)，验证换权后证书仍成立以及实测行对有符号输入的线性。以上均为数学对照，无 Wilson 新采样。

## 离线复算与接口

从解压根目录运行。核心只需 Python 3.10 以上的标准库。Lean 版本见目录内 lean-toolchain，上游完整复算另沿用其依赖。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/ritz-frame/check.py --lean --upstream

核验 [246 项输入](math_tools/handoffs/2026-12-03/ritz-frame/inputs.json)，另跑原 ritz.py 和原完整入口。六份新报告逐字节重建，六个接口样例，[28 条 Lean 标量等式](math_tools/handoffs/2026-12-03/ritz-frame/RitzFrame.lean) 检查依赖。Lean 不覆盖无限格谱锥、条件投影或物理极限。上游固定提交为 [62723f35](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/62723f35cdfd6928d50828d995c48a1d66d07b34/research/unfolded-cone-2026-12-03/math_tools/handoffs/2026-12-03/unfolded-cone/README.md)，原包 SHA256 为 `220cd912f72b4863b46796e05b331ce1d311238ba0ef06b1f23125786de5352b`。

在本卡目录内，以下各入口从标准输入读取 JSON。整数或分数字符串可精确表示输入，实矩阵均为二维行表。若为复数，先将全部 Gram 一致地实化。

* [price.py](math_tools/handoffs/2026-12-03/ritz-frame/price.py) 的 row 模式接受 A、E、K、J。K 是从 0 开始的矩阵列表，J 是单个 \(J_\ell\)，skip 为 \(\ell\)，阶数自动取 K 长度减 skip。b 默认 1，采用一格空间差。输出空间下端、[式 (4)](math_tools/handoffs/2026-12-03/ritz-frame/ENERGY.md) 的成本和已付下端。
* [sandwich.py](math_tools/handoffs/2026-12-03/ritz-frame/sandwich.py) 的 row 模式把 J 换成从 0 起的矩阵列表，另给非负整数 m。ratio2 默认 \(1/b^2\)，可用已证明的其他联合锥系数。返回两侧成本、最小下端和试词族上端。可选 loss 为原 \(W^*(I-T)W\) 的直接对照，eta 为要求的相对下端。
* 两个 row 模式都接受 S 和 mix。S 的每列给一个目标组合，mix 每列给一把合成试词。若给 old 正整数而不提供 mix，则将头 old 列当成原始旧试词，一次性从其余试词中扣去等时投影，对 K、J、E 全部作同一变换。此操作要求合表确有相容的梯度表示。
* [frozen.py](math_tools/handoffs/2026-12-03/ritz-frame/frozen.py) 的 train 模式读取与 sandwich 相同的输入，若要扣旧列，先给明确的 mix。将输出原样作为 design，和独立留出矩 raw 组成顶层对象交给 score 模式。它直接返回式 (21) 的 margin 矩阵，不在留出矩上解方程或拟合。统计误差与同相匹配须另证。

最小样例为

    echo '{"A":[[1]],"E":[[1]],"K":[[[1]],[["1/2"]],[["1/4"]]],"J":[[[2]],[[1]],[["1/2"]],[["1/4"]]],"b":1,"m":1,"eta":"1/2"}' | python3 -B sandwich.py row

该行两侧成本均为 2，时间损失已付 \(1/2\)。实际数据不能通过丢掉交叉、把真空换成裸热圆或在同一留出数据上挑方向来满足检验。输入的有限矩相容性检查不能证明整张表来自原场。

## 来源与适用范围

2026 年 12 月 3 日查阅项目公共源和第 28 轮[来源表](math_tools/handoffs/2026-12-03/ritz-frame/../corner-team/seed28-sources.md)。与第 27 轮同一份 48 小时扫描，摘要为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。本轮只采用原始转移框架、正交多项式和球面积分公式。具体输入已在各节就地链接。首系数、固定表构造及互补成本夹逼为本卡推导，外部资料未替这些结论提供 Wilson 动力学正下端。

## 尚缺的物理输入

固定表的估计没有控制步数随格距和晚时一起增长时的成本。试词的时间条件像也不保证空间局域。需要按同一物理间隔先匹配指定相，在稠密正能源全部前缀上用同一正数控制式 (21)。本轮没有得到这个量，也没有把有限表最慢方向的正号作为质量间隙证明。
