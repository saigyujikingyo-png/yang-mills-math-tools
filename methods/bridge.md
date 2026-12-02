# 四张真实切片的最坏钉端最大相关

工作稿中的条件定理

## 假设

物理厚度 ab→ℓ>0，对全部端面、全部中间切片函数及所需格距、空间尺寸有统一 c_b≤c<1/2。

## 结论

c_(kb)≤1/[2 cosh(k arcosh(1/(2c)))]。有限空间物理真空隙下界为 arcosh(1/(2c))/ℓ。在各周期至少四的各向同性四维 SU(2) Wilson 格，0≤9β<1 时，任意过去重加权与相隔图距离 d 的 k 条链接之间最大相关平方至多 min(1,k(9β)^d)。再作未来局部筛选可除以逐边界条件接受率下界。基本方环的正迹筛选可用 1/(1+exp(12β)) 作此下界。

## 适用范围和待证输入

原轨迹的统一 c 仍待证明。把局部结果拼成整层估计还要控制遗漏链接的记忆，尺度细化还须控制物理支撑与影响矩阵。要到指定相还要 thermal-limit 的热或场输入。

## Lean

`YMTools.right_filter_event_budget`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/bridge_recursion.py](../scalar/bridge_recursion.py)
- [math_tools/tool.py](../math_tools/tool.py)

## 外部参照

- 正转移的物理时间、规范投影和内积。 [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)
- 给定其余站点的两块相关比较和边缘化。将所得静态比较应用于真实 Wilson 时间核才得到项目的拼接。 [Leake、Li，区块动力学定理 3](https://arxiv.org/html/2611.05228v1#S1.SS2)
- 比较独立乘积中的最大相关，对照最坏端面范数。 [Peyre，最大相关的张量化](https://arxiv.org/abs/1004.1602)
- 对钉边后链接应用单点比较，求从输出首次到达历史的影响路径和。 [Rebeschini 与 van Handel，Gibbs 测度比较定理，推论 2.6](https://arxiv.org/pdf/1308.4117#page=8)
- 用信道总变差直径控制任意输入先验下的最大相关平方。 [Polyanskiy 与 Wu，强数据处理不等式，定理 1 与式 (9)](https://arxiv.org/pdf/1508.06025#page=5)
