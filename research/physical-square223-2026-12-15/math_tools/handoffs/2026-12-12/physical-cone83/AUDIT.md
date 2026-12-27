# 版本和审计清单

## 1　所用的历史

十月源固定为 [OpenAI-YM-20261028 的 3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。在 [ConstructionRun](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31) 取同一份存在证书，在 [Accepted](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73) 读取它的时钟。此处依赖具体构造的支持和惩罚条件。只给一个满足 Wilson 作用的形式极限，无法据此调用 (P4)。

* [层输入清单](../physical-rg83/INPUT.md)列出本轮概率核所用的路径长度、代价与协变。第二项独立的[标签清单](../physical-ward83/LABELS.md)追踪原裸词及四级系数。
* 设本地上游快照的根目录为变量 OCTOBER，在本发行包的根目录可执行

```sh
base=math_tools/handoffs/2026-12-12
python3 -B "$base/physical-rg83/check.py" --october "$OCTOBER"
python3 -IB "$base/physical-ward83/sources.py" "$OCTOBER"
```

两个清单分别核对 32 份和 56 份源文件，有重叠。第一份还检查 42 处行号定位。SHA-256 与行号检验限定引用版本。本文没有对十月稿做整库重编译，本轮换带、插值、热尾及扩张推导也尚未形式化。

## 2　可推翻证明的检查点

| 项 | 审核时应保留的条件 |
|---|---|
| (P3)–(P4) | 互信息取真实边缘。给定粗带后的两个细场需要条件独立复制，最后还要对粗带平均。 |
| (P10)–(P13) | 原场正密度与有符号局部表示分别处理。先给出相对误差，才能交换两份带。 |
| (P14)–(P25) | 反射复制仅用于符合细格轴的原事件。按真实胞宽检查坏胞长簇、好区截断、混合差与回到真概率的代价。 |
| (2)–(6) | 本圆上四分之一切口使用正谱和正核。固定阶常数可依赖阶数，不能当作在 \(R\) 左侧 Taylor 展开的收敛半径。 |
| (7)–(9) | 每个相先取一个严格内窗的有界见证。斜环上端只在待反证的格上调用。保持原物理盒、原细化次序与相分解。 |
| (10)–(11) | 条件小球按原概率计算。相同的分离相关不代表两个普通格场的平方误差小。 |
| (1661)–(1668) | 同一个裸耦合上扩三轴。启动纯度为单独未证的物理输入。 |

## 3　方法对照与未付项目

对照 [反射正性与棋盘估计的经典论述](https://www.math.caltech.edu/SimonPapers/93.pdf) 时，本稿保留原格的对齐和稀疏测试。群的填充在 [LIFT](LIFT.md) 单列。本轮跟踪了[项目 PR 的补充讨论](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)，没有借其中的动力学结论。前序第 82 轮的[小空间盒与中心翻转](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/97a55f79b35f57911f2212d576ec619ea0940130/research/spatial-horizon82-2026-12-12)适用另一组尺度。

当前缺口仍是短于 \(R\) 的同一热迹。足够的估计可写成沿原先后次序在 \(t_R\to\infty\) 时有 \(J_R(t_R)\le R^3 e^{-ct_R}\)，其中 \(c>0\)。对单盒 \(Z\) 改变归一化、未拿到有限体积一致性的中心扇区估计、有限阶熵界，都不能自行补足此行。
