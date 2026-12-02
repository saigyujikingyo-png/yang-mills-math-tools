# 从相邻空间片删去一个与弱裸耦合尺度同阶的作用力项

在原四维各向同性 \(SU(2)\) Wilson 格上，将中心两侧第一张**空间片**上的链接分类积分。即使保留全部时间链接，这个操作也能使作用力分母下降。所得下界与体积无关。在幅度不过度集中、下文式 (4) 明确规定的中心扰动上，弱裸耦合时删去的量至少是 \((1/18-o(1))\beta\,\mathbb E\|v\|^2\)。分子的大小、分母中其余项和延长时间圆的代价决定能否把这一步推进到物理质量隙。[整带作用力的最小分母](mixed_band_mean_force.md) · [真实时间链接的相应估计](mixed_band_checkerboard_bound.md) · [原 Wilson 链接和基本面](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

## 原分子与新分母

空间三边为至少四格的偶数，时间圆 \(2B\)，带宽 \(2\le k<B\)。第 \(B\) 步的中心片为 \(C\)，参考片为 \(z\)，带端在 \(B\pm k\)。只在中心扰动空间链接 \(e\)，其 Lie 代数分量为 \(v_e(C,z)\)，记 \(D_0=\mathbb EF_0^2\)，其中 \(F_0=-\operatorname{div}v-v\ell\)，\(\ell\) 是真实路径对数权。两张邻片 \(B\pm1\) 都严格位于带内。

给每条邻片空间边分配一个类别 \(j=(d,p)\)，\(d\) 是它的空间方向，\(p\) 是起点其余两个空间坐标之和的奇偶性。共有六类。每次在前后两片上同时积分一类，所选的任何两条链接都不在同一个基本面上。正空间移位接缝只需按真实邻接关系标号。记 \(P_j F_0\) 为条件于其余变量的均值，\(F_S=\sum_j P_jF_0/6\)，\(D_S=\mathbb EF_S^2\)。这些操作都保留中心、参考、带端、外部和标记。故 \(F_S\) 仍满足中心估计所需的同一个有符号协方差、同一个带端零条件均值。由投影恒等式，
\[
 D_0-D_S=\frac16\sum_j\mathbb E\operatorname{Var}(F_0\mid\text{保留变量}_j)
        +\frac16\sum_j\mathbb E(P_jF_0-F_S)^2 .
 \tag{1}
\]
这是总体变分分母的下降。只观测时间宽一格时所选邻片本身就是端片，需使用保留它的其他积分方式。[时间链接的实测比较](mixed_band_checkerboard.md) · [早期格点单链接积分](https://doi.org/10.1016/0370-2693(83)90930-9)

## 每条邻片空间边的可观测下界

用四元数 \(\mathbb R^4\) 内积书写六个包含邻片正链接 \(x\) 的基本面半迹 \(P_i=x\cdot s_i\)，每个 \(s_i\) 是由其余三条有向链接组成的单位四元数。编号 \(0\) 留给含有对应中心边 \(e\) 的电面。给定其余场时，
\[
 p(x)\propto e^{a\cdot x},\quad a=\beta\sum_{i=0}^5s_i,\qquad
 F_0= f_\mathrm{rest}+b\cdot x,\quad |b|=\beta |v_e|,\quad b\perp s_0 .
\]
原因是中心只在这一张电面上改变 \(s_0\)，单位链接的左乘切向量经过其他两条固定的时间链接后仍与单位四元数 \(s_0\) 正交。对同一所选类别，仿射系数和条件密度同时按各条链接分离。

令 \(A(r)=I_2(r)/I_1(r)\)，\(s_\beta=A(6\beta)/(6\beta)\)，\(c_\beta=A'(6\beta)\)。\(S^3\) 单链接协方差在 \(\hat a\) 横向、纵向的本征值分别为 \(A(|a|)/|a|\) 和 \(A'(|a|)\)，前者至少为 \(s_\beta\)，后者至少为 \(c_\beta\)，且 \(s_\beta\ge c_\beta>0\)。定义能从保留链接直接计算的量
\[
 K_{e,\pm}=\frac16\,s_0\cdot\sum_{i=0}^5s_i,\qquad
 \langle K^2\rangle_v=
 \frac{\mathbb E\sum_{\pm,e}|v_e|^2 K_{e,\pm}^2}{2\,\mathbb E\|v\|^2}.
\]
当 \(v_e\ne0,a\ne0\) 时有 \(|P_{a^\perp}\hat b|^2\ge(\hat a\cdot s_0)^2\ge K^2\)，用到了 \(b\perp s_0,\ |\sum s_i|\le6\)。在退化点按连续界或 \(K=0\) 处理。把逐链接协方差代回 (1)，从两侧、六类的准确计数得到
\[
 \boxed{\displaystyle
 D_0-D_S\ \ge\ \frac{\beta^2}{3}\,\mathbb E\|v\|^2
        [c_\beta+(s_\beta-c_\beta)\langle K^2\rangle_v].}
 \tag{2}
\]
各量取同一真实正 Wilson 律的期望，适用于三种接缝的正混合。若只用 \(K^2\ge0\)，系数 \(\beta^2 c_\beta/3\) 在 \(\beta=2.510363\) 为 0.0133757，\(\beta\to\infty\) 时趋于 \(1/72\)。计算中的 Hessian、Bessel 比值及局部几何不等式另有独立核对。[单链接协方差的单调性与渐近](mixed_band_checkerboard_bound.md) · [直接球积分复核](mixed_band_spatial_bound.py)

## 空间链接与周围基本面的对齐

令 \(d_i=1-P_i\in[0,2]\)。从 \(1-s_i\cdot s_0=|s_i-s_0|^2/2\le2(d_i+d_0)\) 及 \(|K|\le1\) 可得逐构型界
\[
     0\le 1-K^2\le4\left(d_0+\frac16\sum_i d_i\right).
 \tag{3}
\]
无权的平均基本面缺陷在弱裸耦合变小，而且所需的上界可独立于格数。为说明这一点，记 \(S=\sum_p(1-P_p),\ Z(\beta)=\int e^{-\beta S}dH,\ N_p=6|\Lambda|,\ N_\ell=4|\Lambda|\)，其中积 Haar 已归一。令每条链接离单位元的球面距离均不超过 \(1/(4\sqrt\beta)\)，\(\beta\ge1\)。每张面的距离至多是四边的距离和，故 \(\beta S\le N_p/2\)。每条链接落在该球内的 Haar 概率至少 \(c\,\beta^{-3/2}\)，\(c>0\) 为绝对常数。由这一事件的配分下界及 \(-\log Z\) 的凹性，
\[
 \frac{\mathbb E_\beta S}{N_p}
 \le \frac{-\log Z(\beta)}{\beta N_p}
 \le \frac{C+\log\beta}{\beta}.
\]
例如球概率用 \((2/\pi)\int_0^r\sin^2\theta\,d\theta\ge8r^3/(3\pi^3)\) 即可，故 \(C=1/2+(2/3)\log(24\pi^3)\) 是显式选择。论证逐个适用于所有平移正接缝。各接缝在真实移位环面上都有时空平移对称性。记 \(d_t,d_s\) 分别为三种电面、三种磁面取向的平均缺陷，\(d_\beta=(d_t+d_s)/2\)。对两侧及全部中心边均匀枚举，(3) 的 \(i=0\) 项在 \(1-s_i\cdot s_0\) 中恰为零，另外五项含一张电面和四张磁面。这给 \(\overline{\mathbb E}(1-K^2)\le4d_t+(8/3)d_s\le8d_\beta\)，独立于空间体积和圆长。这里使用小 Haar 球只为上界，具体样本仍在完整作用的原路径上。[原有限格概率律](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

令 \(\overline{\mathbb E}\) 表示对场、两侧及均匀空间边一起平均，记 \(w=|v_e|^2\)，\(R_2=(\overline{\mathbb E}w^2)^{1/2}/\overline{\mathbb E}w\)。因 \(0\le1-K^2\le1\)，Cauchy–Schwarz 和 (3) 给
\[
 1-\langle K^2\rangle_v
       \le R_2\sqrt{8d_\beta}
       \le R_2\sqrt{8(C+\log\beta)/\beta}.
\]
在任意上述有限格序列上，若
\[
 R_2\sqrt{(1+\log\beta)/\beta}\to0,\qquad \beta\to\infty ,
 \tag{4}
\]
则由 \(s_\beta\sim1/(6\beta)\) 及 (2) 得
\[
 \boxed{\displaystyle
 \liminf\frac{D_0-D_S}{\beta\,\mathbb E\|v\|^2}\ \ge\ \frac1{18}.}
 \tag{5}
\]
例如一致有界的 \(R_2\) 即足够。此结论允许空间大小、中心距参考的步数及带宽随 \(\beta\) 改变。式 (5) 度量的是相对于扰动梯度的短程代价，阻止了一个本来会按 \(\beta\) 增长的项完整留在分母中。

这种条件与非零有符号分子可同时达到。在 \(A_-\) 在规范不变空间非零的每个有限格上，取中心后验 \(g=C_B/S_B\)。它是实解析函数，对中心的梯度在至少一个空间方向并非恒零。否则 \(g\) 对中心为常数，从平移轨道求和与转移单射便得 \(C_B=0\)。中心与参考一起平移对称，故该方向上每个位置的链接梯度都非恒零。实解析且正密度给这些梯度的范数几乎处处非零。令
\[
 v_e=\nabla_e g/(\varepsilon+|\nabla_e g|^2)^{1/2}.
\]
对每个有限格单独取足够小的 \(\varepsilon>0\)，至少三分之一的边在 \(\varepsilon\downarrow0\) 时其 \(w\) 几乎处处趋于一，因而可取到 \(\overline{\mathbb E}w\ge1/6\)。由 \(w\le1\) 得 \(R_2\le\sqrt6\)，且 \(A_v=\mathbb E\sum_e\langle\nabla_e g,v_e\rangle>0\)。对这一族场还可直接用 \(1-\langle K^2\rangle_v\le6\overline{\mathbb E}(1-K^2)\le48d_\beta\)。于是 \((D_0-D_S)/(\beta\mathbb E\|v\|^2)\ge A(6\beta)(1-48d_\beta)_+/18=1/18-O((1+\log\beta)/\beta)\)，末项描述下界函数的弱裸耦合渐近。这里始终对真实随机参考片取平均。构造使用真实后验，\(\varepsilon\)、散度和信号的相对量级均可依赖格点与体积。[有限格解析性和签名非零](mixed_magnetic_tangent.md)

在 \(6^4,\beta=2.510363\) 的同一批 24 条真实 Wilson 链上，实测 \(\langle K^2\rangle_v=0.361280\pm0.000060\)，由形状下界 (2) 得绝对降幅下界函数的点估 \(3.9292\times10^{-5}\)。逐边精确条件方差的类别平均为 \((1.05263\pm0.00227)\times10^{-4}\)，另有条件均值之间的差。合计 (1) 得 \(D_0-D_S=(1.91596\pm0.00516)\times10^{-4}\)，占原分母的 \(0.75865\%\pm0.00562\%\)。这些是固定格距、同场配对的工作标准误。还可将每条边对 \(F_0\) 的线性项单独用该边的条件均值替换，合成为另一个保留相同短臂协方差的量。在本数据上它使分母降幅达到 \(2.303\%\pm0.046\%\)。其方差含相邻边的相关，必须在同场计算。[相邻空间片同轨复核与数据](mixed_band_spatial_hit.md)

质量判据中的量是 \(A_v^2/(uD_*)\)。式 (5) 控制 \(D_0-D_S\) 的一个有物理尺度的部分，尚需给 \(D_S\) 或继续积分后的 \(D_*\) 作上界，并使分子相对于 \(u\) 维持足够份额。一个可直接检验的量是对真实正桥做成串条件更新后的 \(D_m/(\beta\mathbb E\|v\|^2)\)，同时保留分子与端点读数。这能逐层区分保留下来的短程代价和与中心相关的低能信号。转移矩阵的其他近期研究同样将去截断时保留非零态及谱下界列为两个待控制的问题。[从单段迭代到质量的条件](mixed_center_iteration.md) · [近期固定格距谱估计与连续判据](https://arxiv.org/abs/2611.11534)
