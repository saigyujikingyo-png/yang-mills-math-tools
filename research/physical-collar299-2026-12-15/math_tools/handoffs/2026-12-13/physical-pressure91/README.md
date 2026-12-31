# 第 91 轮　真实热压的单边估计、尺度平均和有限盒判据

**结论边界。** 本目录是十月原运行的两层实形状表上的纸面研究。
获得普通热能控制真实压力的局部估计，以及几项蕴含全部指定支撑相共同正隙的充分条件。
没有证明原 Wilson 轨道满足所需的冷端上界。无额外输入时，尚未把 \(b=O(u^2)\) 的通用幂降低，
也未解决质量间隙。未作 Lean 形式化。

固定物理单位 \(u_0>0,\ u=u_0e^x\)。在同一张第二层实表上记
\[
 b(x)=u^4P(\infty,u,u,u),\quad F(x)=\log Z(u,u,u,u),\quad
 w_i=uE_i(u^3),\quad M=\frac{\sum_i w_i e^{-w_i}}{\sum_i e^{-w_i}},
 \quad I(X)=\int_0^X b,\quad Y(X)=\max_{0\le x\le X}F(x).
\]
普通 \(Z\) 减去同一裸参数的全无限体积压强，\(E_i\) 另以每只空间盒的真空为零。
热权计完整 Gauss 空间和所有重数。下文的 \(\log X\) 已是物理长度的二重对数。

## 1　真实压力和长时判据

1. **单边能级导数。** [STRIP (61)–(68)](STRIP.md) 在左右不等宽的竖带中扣去首指数割线，
   得到向右伸长时的有序热根上导数。左边的斜率误差只按右侧带宽的平方进入。
   对 \(h-l\ge2,\ 0<\eta<1,\ D=\int_{l-1}^h M\)，得到
   \[
       \frac{b(h)}4\le\int_l^h b
          \le \eta\int_{l-3}^l b+C_\eta D(1+D)^{3/2}.
   \]
   所以长度三的热能积分有界即给 \(b\) 有界，趋零即给 \(b\to0\)。
   若 \(I(X)\to\infty\)，充分大时必有
   \(\int_0^X M\ge I(X)^{2/5}/16000\)。
2. **无点态衰减假设。** [KINETIC (51)–(57)](KINETIC.md) 从局部热迹接近整数推出四轴正谱的平台收缩，
   再由 STRIP 得以下充分条件
   \[
     \int_1^\infty \exp\!\left[-4I(X)+I(X)^{2/5}/5000\right]dX=\infty .
   \]
   比如沿一列 \(4I(X)\le\log X+o((\log X)^{2/5})\) 即可。
   [CHARGED (58)](CHARGED.md) 另证固定长度内的绝对热能费用足够小时，
   全部 \(uE_i\le1\) 的态均为零整数动量，允许任意多个静止态。
3. **容许稀疏尖峰。** 令 \(c_0=0.78245\)。[STATIC (69)](STATIC.md) 给出下列任一项均足够
   \[
   \begin{aligned}
    & b\to0,\qquad \liminf_{X\to\infty}I(X)/(1+Y(X))\le c_0,\\
    & I(X)\le(c_0+o(1))\log X,\qquad
      \int_0^X b\min(1,b)=o(\log X)\quad\text{沿一列 }X\to\infty .
   \end{aligned}
   \]
   第一行也可使用 [第 90 轮 FRONTIER (R7)](../physical-superlinear90/FRONTIER.md) 的分母。
   若 \(b>0,\ b\to0\)，该分母是 \(-\log\sup_{y\ge X-\log2}b(y)\) 与
   \(-\frac{17}{48}\log b(X)\) 的较大者。有限处 \(b=0\) 可直接用伸盒。
   不依赖本轮外部权重的精简手算版本为 [JOINT (40)](JOINT.md) 的 \(0.7622\)。
4. **只看平均热能。** [ENERGY (74)](ENERGY.md) 允许把第三项换成
   \(\int_0^X M\le(0.53245+o(1))\log X,\ \int_0^X M^{5/2}=o(\log X)\)
   在同一列偶整数 \(X\to\infty\) 上成立。第二个积分也可用较弱的短段平均条件。
   独立地，\(\liminf\int_0^X M/(\log X)^{2/5}=0\) 已足够。

## 2　如何在原作用上读数

* [GAUGE (46)–(48)](GAUGE.md) 比较 \((m^4 n,n,n,n)\) 与 \((mn)^4\) 两只同体积普通盒。
  无须分别计算真空密度。矩形对立方的对数配分差记为 \(J_{m^4}(x)\)。
  它可由两盒总面期望差在裸位移 \([-c_Gx,H]\) 上的积分和短圆锚点得到。
  正位移趋向短圆，负位移趋向长时。热端常数不能替代负位移段。
* [FINITE (75)–(77)](FINITE.md) 给整段压力的有限盒上端。
  给定 \(X\)，只取一个 \(m=\lceil(X\log(2+X))^{1/4}\rceil\)。
  将第 1 节第 2 项的子列例子或第 3 项第二行中的 \(b\) 换成
  \(m^{-4}(J_{m^4})_+\)，仍足够。
  每次先固定 \(X,m\) 取实表，再增大 \(X\)。不需要未证明的联合极限。
* 若只接受固定两种形状，[COST (16)](COST.md) 的一项充分条件为
  \[
    \liminf_{X\to\infty}
       \frac{\sup_{0\le Y\le X}\int_0^Y J_{16}(x)\,dx}{\log X}
                    <15/4-\log2 .
  \]
  证明依次见 [BALANCE](BALANCE.md)、[PLATEAU](PLATEAU.md)、[COST](COST.md)。
* [SIGN](SIGN.md) 给一个限制。任一固定奇数 \(n\ge3\) 和指定有限强度门槛上，
  存在紧连通 \(SU(2)\) 的一个忠实表示，使上面 \(m=2\) 的总面期望差
  在两个超过门槛的强度严格异号。表示可以依赖于 \(n\) 与门槛。
  这不排除固定表示沿原细化历史的某种符号律。

## 3　压力系数的推导与复算

[AVERAGE](AVERAGE.md) 用已经出现的最大普通配分作权，
在保留计数常数的同时得到每个正形状的 \(\frac12\,dE/E\) 谱密度下端。
[ENTROPY 第 1 节](ENTROPY.md) 保留低端可能损失的质量，
[WINDOW](WINDOW.md) 删去总费用可忽略的高压段。
[STATIC](STATIC.md) 由静态计数差的分布导数恢复同轮
[FLUX](../physical-entropy91/FLUX.md) 的三份正测度，再加入极限压力的支撑线。
[DUAL](DUAL.md)、[ENTROPY](ENTROPY.md)、[JOINT](JOINT.md)
还给出三种较小的手算比较。

**复核提示。** 当时的同轮形状程序在第二个及其后分段重置了幂权，漏付起始次数。
本目录 [CERTIFICATE](CERTIFICATE.md) 写明位置、修正、旧权重恢复和新权重验证。
改正后旧权重把展开中心从 32 移至 64，仍严格保住原数值。
新权重在 28 个空间形状、898 行上检验，含 40 个非零支撑线权，
最终系数严格大于 \(0.782453869421\)。浮点搜索末次超时，只使用此前保留的候选向量，
证明由整数核验给出，不主张最优性。

从项目根进入本目录后执行

~~~sh
cd math_tools/handoffs/2026-12-13/physical-pressure91
python3 -B check.py
OPENBLAS_NUM_THREADS=1 python3 -B uvcheck.py
python3 -B verify_cap.py --recenter 64 ../physical-entropy91/shape_flux.json
python3 -B verify_cap.py cap.json
~~~

前者还检验 \(n=3\) 的两种面边界矩阵，模二秩均为 3885，只有长盒允许奇面积闭面。
uvcheck.py 需要 NumPy、SciPy，其余只需 Python 3.12 标准库和同轮行生成器。
这些命令不写文件，输出见 [CHECKS.txt](CHECKS.txt)。这些检查不代替数学输入和极限证明。

## 4　审查范围与直接来源

[初检纪要](AUDIT.md) 独立核查 SEW、SPARSITY、DET、TURNS、HOT。
在指定中心 \(h=0\) 未发现推翻原短时结论的缺项。正向大位移的生产预算和更新后的尺度律
仍须按 [physical-renorm91](../physical-renorm91/README.md) 的条件使用。
本次未独立重证或编译那些上游命题。
原历史、同表限序和逐相回传采用 [第 89 轮来源表](../physical-seed89/SOURCES.md)，
其中 [伸盒 (21)](../physical-seed89/THREE.md) 给无共同隙时
\(b>2^{-70}e^{-3F}\)。横轴解析输入见 [ROOTS](../../2026-12-12/physical-thermal85/ROOTS.md)。

直接源码为十月提交 3456e5e 的
[WilsonExistence](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157)、
[Wilson 面作用和 Haar 权](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L77)、
[面价归一](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L112) 以及
[颜色尺度斜率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L184)。
本目录的长时充分条件不是原 WilsonExistence 陈述中的现成结论。

