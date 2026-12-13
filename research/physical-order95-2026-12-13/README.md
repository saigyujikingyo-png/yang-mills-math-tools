# 第 95 轮　单时距两片的信息密度和热谱张量

**本轮的主结论是有条件的。** 在普通原方体取距离
\(b=C\log R+O(1)\) 的两张片。若一个指定支撑相在 \((0,g)\) 有正谱，
则两片联合律 \(P_b\) 相对本侧边缘乘积 \(S\) 的真信息密度必须以固定正概率
达到每个严格低于 \(3-2Cg\) 的正幂。换言之，对 \(0<\alpha<3\) 有
\[
  \boxed{\displaystyle
    \liminf_R\liminf_N E_{P_b}\min\!\left(1,
       {[\log(dP_b/dS)]_+\over R^\alpha}\right)=0
          \quad\Longrightarrow\quad
                     \Delta_\xi\ge {3-\alpha\over 2C}}
\]
对原提取中**每一个**指定支撑相成立。这里不取独立收敛出的另一个真空。
原群、固定提取、低窗、形状与原带前提列在 [SOURCES](math_tools/handoffs/2026-12-13/physical-order95/SOURCES.md)。
没有在四维各向同性 Wilson 族证明左侧。有限盒的正性、抽样下界和小表训练误差均不足以替代它。

## 两个主要证明

1. [TWOARMS (45)–(51)](math_tools/handoffs/2026-12-13/physical-order95/TWOARMS.md) 在同一锚点两侧各留时长 \(b\)，
   删掉信息过高的端点对。剩下两臂具有同一 Hilbert–Schmidt 边界，
   不用它与原转移对易。对切口的相邻片交换作积分，
   消去总时长共同费用，用到的上端是边界**平方范数的对数**。
   原盒先固定，微小步与真格距分开。由此低窗的真实次序信号需要真概率下端。
2. [RANK (52)–(53)](math_tools/handoffs/2026-12-13/physical-order95/RANK.md) 允许任意带符号、复数分解和任意局部辅助空间。
   只要 \(\alpha<3-2Cg\)，秩 \(\exp(R^\alpha)\) 的全部两栏试张量
   都会留下有统一下端的误差。线性版按联合密度的一范数，平方根振幅版按二范数。
   反方向，若能实际构造逼近，即可应用上框。真实独立配对与真同圆不能混淆。

## 同一任务的其他入口

|目的|结果与局限|
|---|---|
|直接测三片|[SQUARE](math_tools/handoffs/2026-12-13/physical-order95/SQUARE.md) 用正核的倒数比较，把远片次序降到相邻两片次序。[PORTAL](math_tools/handoffs/2026-12-13/physical-order95/PORTAL.md) 检查指数。[NEUTRAL](math_tools/handoffs/2026-12-13/physical-order95/NEUTRAL.md)、[MASK](math_tools/handoffs/2026-12-13/physical-pair95/MASK.md) 允许在普通圆逐栏隐去有限中心。|
|减少读数|[CURL](math_tools/handoffs/2026-12-13/physical-order95/CURL.md)、[SIX](math_tools/handoffs/2026-12-13/physical-order95/SIX.md)、[SLAB](math_tools/handoffs/2026-12-13/physical-order95/SLAB.md) 证明基本 \(SU(2)\) 正向有根磁面的导数几乎处处可逆且有全局多解，给空间片和整带的光滑实数表。实数的位长尚未控制。[QUARTER](math_tools/handoffs/2026-12-13/physical-relax95/QUARTER.md) 另给取四分之一柱的有误差恢复。|
|删去精确时空位置|[FIVE](math_tools/handoffs/2026-12-13/physical-order95/FIVE.md)、[REFLECT](math_tools/handoffs/2026-12-13/physical-order95/REFLECT.md)、[BRACKET](math_tools/handoffs/2026-12-13/physical-order95/BRACKET.md) 比较反射和区间读数。[ERASE](math_tools/handoffs/2026-12-13/physical-coarse95/ERASE.md) 以随机公示时距换去空间平移标签。须保留各自指定时距和误差。|
|不随顶格增长的报告|[NOISE](math_tools/handoffs/2026-12-13/physical-order95/NOISE.md) 直接编码最后一步真噪声的混合分量，逐栏重生完整带。位数降到 \(R^{3+o(1)}\)，不保证报告个数或最优后验的求解时间。|
|不使用混合圆得分|[ONEPAIR](math_tools/handoffs/2026-12-13/physical-order95/ONEPAIR.md) 给较弱幂次的真路径证明。[PATH](math_tools/handoffs/2026-12-13/physical-order95/PATH.md) 与 [BOUNDED](math_tools/handoffs/2026-12-13/physical-pair95/BOUNDED.md) 另用两个相邻时距的边缘差。|
|长短圆拼接|[BACKTRACK (30)–(34)](math_tools/handoffs/2026-12-13/physical-order95/BACKTRACK.md) 的调和平均给反向矩。若 \(K_s\le m^{3/2+o(1)}\)，预权 \(m^{7/4}\) 时仅改 \(4s\) 的长圆回程，理想换号率已趋一。实际可逆运输的分母损失另计。|

## 复算

在本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py
~~~

[circle.py](math_tools/handoffs/2026-12-13/physical-order95/circle.py) 使用整数、分数与开方包络，
[curl.py](math_tools/handoffs/2026-12-13/physical-order95/curl.py) 重算多项式秩和例外块，
[backtrack.py](math_tools/handoffs/2026-12-13/physical-order95/backtrack.py) 用正核及完整短路径核算反向矩和两种费用。
[path.py](math_tools/handoffs/2026-12-13/physical-order95/path.py) 枚举 59,896 条路径，
[arms.py](math_tools/handoffs/2026-12-13/physical-order95/arms.py) 检查 1,080 份连续时间小核，
其中 361 份保留非平凡截断且截核与原转移不对易。
后两份脚本是数值回归。所有结果与 [冻结记录](math_tools/handoffs/2026-12-13/physical-order95/results.json) 比对。
其余三套复算分别见 [附卷一](math_tools/handoffs/2026-12-13/physical-relax95/README.md)、
[附卷二](math_tools/handoffs/2026-12-13/physical-pair95/README.md) 和 [附卷三](math_tools/handoffs/2026-12-13/physical-coarse95/README.md)。
新推导未做整份形式化，未新开生产链。
