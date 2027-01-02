# CL · 从逐步调度读出反例适用的强度

**CONDITIONAL。** [NR](NEAR.md)、[GS](GAUGE.md) 可用于任意给定增长率的真实裸参数。现在单独核对 [Pei v1](https://hexagonmath.org/pdf/2701.01119v1#page=14) 的调度能给出哪个增长率。计算只使用参考立方盒轨道，不要求 ETD61 对两只立方盒的推广。仍须采用该文 Hypothesis 2.2 及相应修正。

若只有 (3.9)，固定末层逆耦合 b、$h\asymp D_N$，能用的上界为 $B=2b_0$。若使用 [§3.5 (3.6)、(3.8)](https://hexagonmath.org/pdf/2701.01119v1#page=13) 和 [附录 F，定理 F.2](https://hexagonmath.org/pdf/2701.01119v1#page=102) 的同一调度，则可更精确。写 $D_N=\prod_{m=1}^N L_m$，$b_0=11/(3\pi^2)$。从 m 到 $m-1$ 的一次更新满足
$$
 \left|\beta_m^N-\beta_{m-1}^N-b_0\log L_m\right|
 \le (c_\beta(J_m)+1)\le\min(b_0/4,J_m^{-2})\log L_m .
$$
同一调度的 $J_m\to\infty$，任何阶段可以很长。对任意固定 M 截开，
$$
 \left|\frac{\beta_N^N-b}{\log D_N}-b_0\right|
 \le \frac{b_0\log D_M}{4\log D_N}+\sup_{m>M}J_m^{-2}.
$$
每步 $L_m\ge3$。先让 N 趋于无穷，再让 M 增大即可。此处允许各个 N 射击到不同的裸参数，不对不同 N 的中间耦合做望远镜。故
$$
 \boxed{\beta_N^N/\log h\longrightarrow b_0,\qquad
 c_*=\frac1{4b_0}=\frac{3\pi^2}{44}\simeq0.67293.}
$$

由此对 $L=4h$，在这个调度上：

* $0<c\le c_*$ 时 [NR4](NEAR.md) 中原版及完整 Ward 版 EX2 积分发散，包括等号。单色残差也受 [GS4](GAUGE.md) 约束。
* $c<c_*$ 时 [OB](ORBIT.md) 的共同轨道均值候选和 [DU](DUAL.md) 的独立双轨道均值候选仍发散。此式没有覆盖等号。
* $rc>c_*$ 时 r 星一组的条件内费用由 [GS2](GAUGE.md) 压到零。费用转移到条件均值的余量，不能宣称整片费用消失。

这些范围只说明各自判据能否使用。不同之处来自控制项的定义。没有建立 $c>c_*$ 时全谱积分有界，也没有建立任一强度的预测下界。若只给 $J_m$ 有界的改造调度、$b$ 与 $\log h$ 同阶增长、或仅有一次给定的生产 $\beta$，须回到实际逐步误差或 NR 的一般参数式。
