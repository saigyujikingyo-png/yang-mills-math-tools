# 原件、外来方法与可重复范围

2026 年 12 月 13 日。当前任务以十月构造的指定提取为对象。本组条件结论沿用
[第 97 轮的原件位置和约定](../physical-source97/SOURCES.md)。
[场与参数的原文](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean)
和[格律文件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean)
固定原对象。本轮只审计调用处，不作十月工程的独立全编译声明。
[同轮来源卷](../physical-source98/SOURCES.md)另列近期公开更新。

## 方法的实际迁移

* 核对 OpenAI 的 [215 组形式化范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/215.md)。
  它包括给定相互作用上端的二维有限方格子图、自由边界、\(n\ge3\) 的自旋衰减。
  [独立的各向异性工作](https://arxiv.org/abs/2611.01532) 是给每个固定逆温度取扰动范围。
  两者均没有给这里所需的四维细化率。群别测试要区分二维自旋的连通旋转群
  \(SO(2)\) 和带反射的 \(O(2)\)。后者本身不交换。
* [379 组手稿 §1、§5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf)
  的对象按 [上次散列](../physical-elimination89/readings.json) 核过，PDF 的 SHA256 为
  7800f8d812fefb03a080baf10662fa905cb932aaa3da94c8897eb8477fc385e5。
  [Lean 说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md)
  将有限维的放置与无限维 Hilbert 扩充分开。这里把平均宽度积分用于**熵**，
  直接证明 (29)–(31)。不需要预印本关于渐近谱点存在性的结论。
  [382 组](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md)
  的数论输入未用于实概率或热迹上端。关于其他难题及媒体报道的陈述不作前提。
* [Tate 与 Zelditch](https://arxiv.org/abs/math/0305251)
  给出张量幂中的权及重数渐近。这里固定的是 Wilson 指数级数，
  从整函数平移、Weyl 分母逐根消零推导 (14)–(19)。
  关键是对连续的倾斜参数先控制导数，再比较同一耦合的非零荷与平凡荷。
  本页没有把离散固定次数的渐近直接对实耦合求导。
* [Donnelly 的规范切口熵分解](https://arxiv.org/abs/1109.0036)
  给出边界表示、维数及重数的区分。[CUT](CUT.md) 保留两副本交换矩阵。
  [强次可加](https://doi.org/10.1063/1.1666274)及
  [Poulin 与 Hastings 的熵分解](https://arxiv.org/abs/1012.2050)
  提示以远隔条件项为上界中的可丢项。[STRIPS](STRIPS.md) 在不等宽的环带上
  须给两个排序同样的权重。

## 独立卷的核对

1. [分析侧第二阶段，6cfb1895](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/6cfb189554f76fca40782f387f4d6928fecaac57/research/thermal-tensor-2026-12-13/conditional)。
   包 SHA256 为 8c050acdd567e18fdd1e85eac1c98ea60662ed94a978e5dd76497c8a601485c9。
   重放十项。BARRIER 用中间根在每个外部条件纤维上压住两端根并利用正收缩，
   因而限制整条幂和路径的实际得分。ANISO 的正例有特定的混合面小参数，
   未用于各向同性大耦合。这里的森林证书则直接在原场上作正密度比较。
2. [分析侧第三阶段，55f89ae1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic)。
   本地包 SHA256 为 64975ba64e8f3d0c8ae0b3dcf77d8880d68914eb33355d9cd48cbcce9c9b8a2f。
   本地入口核 28 份文件及六个程序。另检查 PACKET (P4)–(P7)：
   每次固定平移量后前缀框架可逆，反向积分需新树重算，密度相消时必须保留
   \(e^{S(U')-S(U)}\)，外部任意。WIDTH 同读 \(j\) 对时，维度 \(O(jt^3)\)，
   只需每个空间频率的时间绝对行和，\(j\le t\) 时半径可到 \(O(t^2)\)。
   此时成本余量按 \(R^4t^8/\sqrt{\beta}\) 付，给定的更强假设覆盖该项。
   这些是针对性纸面复核。上游边界投影及所有联合极限无需作为本卷的输入。
   该卷按时间位置切网络，本卷 (30) 在两个时间片**内部**按空间位置切纯振幅，
   只有共享标号的归一约定相同。

## 反查表

[orbit.py](orbit.py) 检验非交换投影、树与闭路差异以及有理单边上端。
[sectors.py](sectors.py) 用 \(SU(3)\) 的 \(3+\bar3\) 分支递推到 266 阶。
由后续次数的总维数 \(6^n\) 给正级数和对数导数的有理包络，
Jacobi 行列式的环面积分另作浮点比较。高权导数定理靠证明，抽样不能认证全权格。
[planes.py](planes.py) 在四元数群上逐项压缩交换，枚举小表的方向和间距，
用整数算符号，用浮点量检查熵及欧氏投影的恒等式。没有新开四维生产链。
