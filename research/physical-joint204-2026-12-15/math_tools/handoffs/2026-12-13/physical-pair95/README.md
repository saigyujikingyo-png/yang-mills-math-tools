# 第 95 轮附卷　两张片与高置信度的次序检验

**最短判据。** 取 \(C>0,\ \ell=C\log R+O(1)\) 为整数物理时距。
只抽同一普通 \(R\) 圆。记 \(P,Q\) 依次为在 \(0,\ell\) 与 \(0,\ell+1\)
取得的两栏报告律，\(\rho\) 为共同单栏边缘，\(S=\rho\otimes\rho\)。
置 \(v=\operatorname{TV}(P,Q)\)，\(\theta=v/\log R\)。在下述上游条件及先细后大的原提取上，
\[
 \boxed{\quad
   \liminf_R\liminf_N\left[v+1-\int P^{1-\theta}S^\theta\right]=0
   \quad\Longrightarrow\quad
   \Delta_\xi\ge3/(2C)\quad\text{对每个指定支撑相}.\quad}
\]
\(v=0\) 时积分为一。可用原片，也可用 [COARSE3](../physical-poweraudit94/COARSE3.md)
指定的两张粗带，总共 \(R^{3+o(1)}\) 个群元坐标。还允许逐栏独立抹去中心标号。
该式只含两个距离的普通两栏律，无须输入第三张片、真核比或邻热圆。
其第二项等价地要求在 \(P\) 下
\(v\,(\log(dP/dS))_+/\log R\) 依概率趋零。没有证明真实 Wilson 族已经满足上端。

## 读法

| 目的 | 结论与边界 |
| --- | --- |
| 只用两列的有界上证 | [BOUNDED (B1)–(B10)](BOUNDED.md) 证明上式。等价地可上控 \(\inf_{a\ge0}[(1+a)v+\int(P-R^a S)_+]\)。给定任意 \(a\) 先得到一个上界。该页第 5 节允许 [NOISE](../physical-order95/NOISE.md) 的有限位报告。经验混合给期望上界，需独立真根，未给多项式采样量。 |
| 普通三片同时抹去中心 | [MASK (M1)–(M3)](MASK.md) 在 \(0,\ell,\ell+1\) 或 \(0,\ell,-\ell-1\) 每栏独立隐藏翻转。只需一次三栏公平换序，不需两张额外端片。投影律和普通商律仍可能不同。 |
| 只比两栏总变差 | [TAIL (T2)](TAIL.md) 与 [MASK (M5)](MASK.md) 给 \(Rv/\log R\) 的二重下极限为零便足够。若另有逐锚点平移后的真对数核比除以 \(\log R\) 紧，只须 \(v\to0\)。 |
| 保留大块共同信息 | [LABEL (A1)–(A3)](LABEL.md) 允许先抽共同标签再独立配对，给出完全独立比较失败而标签版成功的标定。[REPORT (R1)–(R5)](REPORT.md) 另用粗报告及真片标签的熵。[TAIL (T10)](TAIL.md) 与 [MASK (M6)](MASK.md) 可用两片试表相对熵。 |
| 直接上控远票后验 | [PAIR (P1)–(P11)](PAIR.md) 给真实两片律的 Schatten 范数证书。两种时距足以取到精确上端的下确界。再加距离 \(2\ell+1\) 的两片律，得到无倍率的双向误差。单个真两片律也唯一确定归一转移，未证反演稳定。 |
| 定位一般正核比较的障碍 | [SHARP (S1)](SHARP.md) 构造一列严格正、正定、格长趋零的转移，短半圆对数迹 \(O(R^2)\)，两片总变差 \(\Theta(1/R)\)，远、近换序后验都不趋零。[LADDER (L1)](LADDER.md) 给固定盒可任意细化的连续时间族，费率 \(O((\log R)^2/R)\)。两例均未实现四维 Wilson 的空间输入。 |

## 推导中的关键量

[LOCAL §2–5](../physical-poweraudit94/LOCAL.md) 的两带事件在一票命中率至少为常数，
另一票的概率由该页二矩估计可保持到 \(R^{-\beta+o(1)}\)，其中 \(\beta>0\)。
[TAIL (T3)–(T5)](TAIL.md) 将移动的对数似然比耦合成两份远票与一项有指数矩的余量，
再把远票交给两份近票。于是低窗迫使近、远各自有一项事件，
一票概率至少为常数，另一票至多 \(R^{-\sigma}\)，\(\sigma>0\)。
这比单独的后验平方常数下端更强。

保留小错报率有两项作用。先把低窗事件从普通圆传到零电荷投影圆，
再将投影三片事件按 [NEUTRAL (7)](../physical-order95/NEUTRAL.md) 传回普通圆，
两次传递后仍保留常数命中率与负幂错报率。
另一方面，正票上的对数比至少达到 \(\sigma\log R\) 的概率有固定下端，
截断对数差可以用两片边缘计算。把两片密度相对独立配对的高尾分开，
得到最上面的有界判据。粗带只须逐栏反向还原，其单栏边缘精确，
所以独立配对项不乘上高阈值放大的还原误差。

## 依赖与复算

使用 [SQUARE](../physical-order95/SQUARE.md) 的正中段倒数估计、
[BRIDGE](../physical-poweraudit94/BRIDGE.md) 的两桥分解、
[LOCAL](../physical-poweraudit94/LOCAL.md) 的正窗与空间行和、
[NEUTRAL](../physical-order95/NEUTRAL.md) 的半圆投影比较。
粗化另用 [COARSE](../physical-speed94/COARSE.md)、
[COARSE3](../physical-poweraudit94/COARSE3.md) 及其引用的群条件和局部核输入。
[NEAR §3](../physical-orderaudit94/NEAR.md) 用于 \(J=O(R\delta)\)。
原 \(R^4\) 盒、每盒细化和支撑相沿用同一构造。
各页中的 \(p_t\) 通常按物理时长作下标，只有 [PAIR](PAIR.md) 用圆长比例。

在项目根执行

~~~sh
python3 -B math_tools/handoffs/2026-12-13/physical-pair95/check.py
~~~

也可在任意目录给出脚本绝对路径。只用 Python 标准库，不写文件。
复核覆盖 72 组试核、36 组桥与尾部检查、1536 个有理双扇区事件、
12 组标签报告、层级半群的小表、81 个有理留存三片格及 7776 个单调映射。
脚本中一般矩阵按浮点容差检查，双扇区、留存分解和有限乘积用有理数。
层级半群的大表只算证明中的层号公式。
数值核对不替代极限证明，未作原场的采样或连续理论的形式验证。
