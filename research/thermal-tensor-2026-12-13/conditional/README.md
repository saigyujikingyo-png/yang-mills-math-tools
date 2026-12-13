# 同一双圆的条件重生与路径费用

分析侧第二阶段，2026 年 12 月 13 日。接[热谱张量、换序后验与正生成](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/3c08efe850cf5df22933fcb324a3ac000b31f617/research/thermal-tensor-2026-12-13)、
[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md)及[第 97 轮原场障碍](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/LOCK.md)。
这里要给物理长短圆的端点亲和度一个可检验的下端。理论与程序按证据强弱分列。

**目前能读到的范围。** 在真实二维紧群格上，有一条一次条件再生可达到端点亲和度的路径。
在四维有限各向异性格上，把这条再生放在一个电方向上，保留实际外链，另外两种电耦合要小。
同一方法还给单独的六层热纯度下端。尚未在各向同性生产族证明相应结论。

## 1　实际判据和三个不同的量

场坐标用普通 Wilson 原链接。取同一空间与裸参数，短圆长 \(s\)，独立长圆长 \(L=ms\)。
两中心空间片 \(x,z\) 互换，短圆保留对径片 \(y\)，长圆保留两向各 \(d=ks\) 的
外端 \(u,v\) 和补弧。记原律和换序律为 \(P,Q\)。短圆按真空首根归一的热迹记 \(K_s\)。
对这五端的混合有
\[
       E\,\mathrm{score}\ \le H\le A_d
       =\operatorname{Aff}(P_{\rm end},Q_{\rm end})\le 1/K_s .
\]
这里的 \(\mathrm{score}\) 指 [COINS](COINS.md) 的有界双向得分，\(H\) 为两条正反路径的亲和度。
其他试验使用自己的公式。[VOTES](VOTES.md) 直接给 \(A_d\) 下端。
热纯度是 \(K_{2s}/K_s^2\)，与这几个量另算。
过线时还需[上游真实几何和提取](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e81305ce408ff339f900e746acb04b5505656c11/research/physical-balance92-2026-12-13/math_tools/handoffs/2026-12-13/physical-balance92/README.md)。
原作用足够的亲和度下端与指定相上的物理质量下界都未证明。

| 入口 | 本轮核验内容 | 不得外推的地方 |
|---|---|---|
| [VOTES](VOTES.md) · [CONTROL](CONTROL.md) | 平衡根独立重启平均至多三票，条件校正可以有界 | 重启一次需要的更新数，校正的局部实现 |
| [ENERGY](ENERGY.md) · [CIRCLE](CIRCLE.md) | 联合平方最小化及有限四元数群上四邻片的反射 | 有符号反射不一定能作为概率核 |
| [TEMPER](TEMPER.md) | 任意有限步的方向费用等式，含非交换核 | 渐近展开另有固定系统的条件 |
| [BARRIER](BARRIER.md) · [CUTS](CUTS.md) | 单调全局混合可指数失效，局部改变作用有显式有限成本 | 此上端不限制理想五片亲和度 |
| [PARITY](PARITY.md) | 二维符号桥、双射及单边费用 | 四维每条边触及更多面 |
| [COINS](COINS.md) · [CYLINDER](CYLINDER.md) | 未知成功率正负幂，紧群四臂和实际重生 | 真实根采样成本另计 |
| [ANISO](ANISO.md) | 两种四维各向异性检验和同盒谱界 | 两张表的耦合、分母和目标不同 |

在 \(12^3\)、短圆六层的两档强方向参数下，
若另外两种电耦合为 \(3/200\)，其余磁权按 (A10) 的约定，
普通同盒纯度严格超过 .99170188 和 .96820934。
另一布局将指定混合面改为 \(9/10000\)，每个真实起点在单向试验中
平均至多 616 或 620 次单臂试投，(A12) 有界读数的期望超过 .942697。
这里均由解析估计与分数运算导出。没有重用第 265 阶段样本作两张表的统计认证。

## 2　独立重放

解压后执行

```sh
python3 -B check.py --quick
python3 -B check.py
```

仅用 Python 3 标准库，保留断言。第一条跳过四元数群枚举和连续抽样实现。
第二条核全套输出字节、文内相对链接、[工具卡](CARDS.md)与散列。
两组 [SU(2) 抽样](sample.json) 使用种子 9621、9622 各 384 个起点。
抽样只核程序方向，浮点与伪随机库差异可能改变结果。
[重启票输入](votes-input.json) 是合成样例，不能作真实外链证据。
[来源](SOURCES.md) 记录同日引用及上游依赖。

[目录索引](catalog.json) 与卡片独立保存。重新生成卡片需要同一研究仓库中的项目渲染器，
离线复算只读已生成版本。所有一般证明均为研究稿，算术程序只验证各自具体命题和实例。
