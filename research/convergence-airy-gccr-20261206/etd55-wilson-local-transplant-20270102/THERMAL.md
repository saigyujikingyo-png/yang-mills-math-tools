# TA · 同一空间盒上的相邻加倍正变差，直接检验离散热力学量

**PROVED-DRAFT，有限格独立结论。** 此处保留每个 N 自己的真空首根，不需要 SP 或 Q 的极限。固定普通 Wilson 裸作用与空间格 $L_1,L_2,L_3$，$V=L_1L_2L_3$。取 $s_i=2^i s_0$，$J=s_M$，$b=2J$，$s_0\ge4$。使用不同时间长度时空间截面和裸参数不变。

[Umeda 等，Fixed Scale Approach to Equation of State in Lattice QCD，(2)–(3)](https://arxiv.org/pdf/0809.2842#page=1) 用固定格距、改变时间周长的办法，把 $p/T^4$ 的变化和相互作用量联系起来。这里直接在有限格的 log 配分上构造整数差分。下式既不需要连续温度插值，也不假定参考温度的压力为零。有限体积量不能直接当作已重整化局域应力张量的迹。

## TA1 · 一只公共冷盒足够，不先付几何误差

记 $g(t)=\log Z(t,L)$，$F(t)=g(t)-t\log\lambda_0$，$Y(t)=t^3 F(t)/V$，
$$
 Y_b(t)=\frac{t^3}{V}\left[g(t)-\frac{t}{b}g(b)\right],
 \qquad A(t)=\frac{t^3}{V}[2g(t)-g(2t)] .
$$
$Y_b$ 可由未归一实际配分直接构造，$Y_b(b)=0$。令 $\mathcal P$ 表示从 $s_0$ 到 J 的上跳量之和。写 $Z_i=Y_b(s_i)$，$Z_{M+1}=0$。因 F 非负递减，有
$$
 \tfrac12Y(s_i)\le Z_i\le Y(s_i)\le A(s_i),\qquad
 A(s_i)=2Z_i-Z_{i+1}/8 .
$$
对 $Z_i=A_i/2+Z_{i+1}/16$ 作一阶差分并取正部，末跳 $Z_{M+1}-Z_M$ 不正。反向估计时，非负序列至终点零的总下降量是 $\mathcal P(Z)+Z_0$。于是
$$
 \mathcal P(Z)\le\tfrac8{15}\mathcal P(A),\qquad
 \mathcal P(A)\le\tfrac{17}8\mathcal P(Z)+\tfrac18 A(s_0).
$$
该线性反演复用 [ETD53 VA2](../etd53-wilson-local-rank-20270102/VARIATION.md)。这里利用**同一冷盒减法恰被加倍算子消去**，在原空间截面上无换盒误差。它没有把未知末档删掉，$Z_M=A(J)/2$ 恰保留末档。

## TA2 · 只收取负向的整档偏差

以 $f_b(t)=[g(t)-t g(b)/b]/V$ 定义有限时间差
$$
 I_b(t)=(t+1)^3[f_b(t)-f_b(t+1)]-(3t^2+3t+1)f_b(t).
$$
这是 $Y_b(t)-Y_b(t+1)$。故有有界锚点时，
$$
 \boxed{\mathcal P(A)=O(1)\quad\Longleftrightarrow\quad
 \sum_{i<M}\left[-\sum_{t=s_i}^{2s_i-1}I_b(t)\right]_+=O(1).}
$$
先按有符号整档合并。即使同一档有大量局部负值也可与正值抵消。更强的充分条件为
$t^3[3f_b(t)-t(f_b(t)-f_b(t+1))]_+\le e_t$，$\sum_t e_t/t=O(1)$。
证明为 $d=f_b(t)-f_b(t+1)\ge0$ 且
$(3t^2+3t+1)f_b(t)-(t+1)^3d\le(t+1)^3(3f_b(t)/t-d)$。
若用实幂谱延拓，在区间内 $Y_b'(u)=u^2[3F(u)+uF'(u)-4u F(b)/b]/V$。最后一项是冷盒校正，不能在单档差上漏掉。

## TA3 · 直接交给 Wilson 观测的三个周长

令 $\bar d_t(\beta)$ 为 $t\times L_1\times L_2\times L_3$ 上六方向均值的每面半迹亏损。当裸耦合为零时，所有周长的 log 配分均为零。由 $d g(t)/d\beta=-6tV\bar d_t$ 得
$$
 Y_b(2s)-Y_b(s)=
 6s^4\int_0^{\beta_N}
 [\bar d_s(v)-16\bar d_{2s}(v)+15\bar d_b(v)]\,dv .
$$
恒定背景严格消去。三盒的平均值可以很大，合并项仍可能很小。每面亏损关于裸耦合非增，因其导数是负的总作用方差除面数。对共同耦合分割，正权项用左端作上界，负权项用右端，反向给下界。测量时需有覆盖全表的共同区间。每一档完成整段积分后再取正部。只在最终 $\beta_N$ 取三个均值不能替代积分。若能在整列上证明各档上端正部可和，就能直接通过原目标；若总下端无界则反证。

**验收边界。** TA1–3 给确切核算方式，尚无真实场上整列的一致上端。它不排除孤立慢模。不同空间截面的 $\bar d_b$ 必须重测，不得把单个已有的 $4^3$ 或 $6^3$ 长时样本代入所有盒。[thermal.py](thermal.py) 用精确有理数核查差分与尖峰，并用真实指数权的有限谱模型检查积分方向。


## TA4 · 现场输入

运行 `python3 -I -B thermal.py table.json`，字段如下。

|字段|约定|
|---|---|
|quantity|`mean_plaquette_deficit`，每面 $1-\operatorname{ReTr}U_p/2$，六方向等权|
|common_action_id、joint_enclosure|同一作用与归一约定的追踪编号、全表同时覆盖的布尔声明|
|spatial、s0、doublings|三个共同空间边、起点、加倍次数 M，均为整数|
|beta|严格递增的裸耦合节点数组，从零到所问值|
|d|以时间周长的十进制字符串为键，各值是按 beta 节点排列的 [下界,上界] 数组，须含从起点到 J 各档及 $2J$|

区间端点和耦合填整数字面量或十进制、分数字符串。程序按 Haar 原点和单调性收紧各列，向外积分。另由 $A(s_0)=12s_0^4\int_0^{\beta_N}(\bar d_{2s_0}-\bar d_{s_0})\,dv$ 给锚点上界。返回每档 $\Delta Y_b$、两组正变差的区间和锚点上端。只验证有理算术及部分必要条件，不认证输入及统计覆盖。含 $s^4$ 的放大会要求足够细的网格，宽区间不可当作发散证据。
