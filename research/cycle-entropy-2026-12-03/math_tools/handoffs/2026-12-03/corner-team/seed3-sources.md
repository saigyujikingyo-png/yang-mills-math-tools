# 用固定物理短圆的两个单侧估计控制压力超额

2026-12-03，资料线。结论是一个有限格比较判据。它只在普通短圆取外层期望，另用一次固定端片的有符号条件积分。对跨格距比较，粗读数只需匹配一个有界标量的单侧差。没有取得指定 Wilson 格族的统一误差界。

## 1. 可直接代入压力和的量

沿用[压力定义与限序](../seed-envelope/CLOCK.md)。取一个**固定偶整数物理长度** \(R\)，端点 \(d=(m,p)\) 使用自身 \(D_m,\beta_{m,p}\)，辅助短圆 \(n=RD_m\)，空间 \((2n)^3\)，实际外盒物理边长 \(P_p>4R\)。不要求 \(n=256\cdot2^j\)。记
\[
 p_d=\frac{Z_d(2n)}{Z_d(n)^2},\qquad p_-=\frac{1601}{1681}=0.95240928019\ldots .
\]
选一次参考端点 \(k\)，在同一 \(R\) 上已有 \(p_k\ge p_0\)。下节构造 \(U_d,G_d\)，其中 \(0\le U_d-p_d\le G_d\)。于是
\[
 \boxed{\quad p_d\ge p_0+U_d-U_k-G_d .\quad}                         \tag{1}
\]
例如 \(p_0\ge0.99,\ U_k-U_d\le0.005,\ G_d\le0.0325\) 就给 \(p_d\ge0.9525>p_-\)。也可以直接核对 \(U_d-G_d\ge p_-\)。这些数是验收示例。假如对充分大的所选 \(P_p\)，在各自充分细的 \(m\) 上都通过，则[原整数增长式与压力和式 (2)、(4)](../seed-envelope/CLOCK.md)给
\[
 \mathcal H_{m,p}\le\log_2 R+6.5.
\]
事实上下一倍距格 \(n_j<2n\) 或恰等于 \(n\)，在截断内且保持命中。直接从 \(n\) 作整数增长还给该耦合在目标空间的物理隙下端 \(0.175/R\)。指定相的最后一步仍用[原分离配对与稠密性](seed2-proof.md)。比较只做一次，无需把误差逐个累加到 \(\log_2 P_p\)。

## 2. 两个单侧估计和可测的余项

取普通 Wilson 物理正转移 \(T\)，写 \(K=T^{n/2}\)。两份独立普通短圆各读两张相隔半周的空间片，记 \(z=(x_1,x_2;y_1,y_2)\)，\(\tau\) 交换 \(y_1,y_2\)。对乘积 Haar 定义
\[
 a=K(x_1,y_1)K(x_2,y_2),\quad b=a\circ\tau,\quad
 u=\log(a/b),\quad d\pi=a^2\,dz/Z(n)^2,\quad
 \nu=(\pi+\tau_*\pi)/2 .
\]
四个半臂相乘的积分是 \(Z(2n)\)。故
\[
 p_d=E_\nu\operatorname{sech}u,\qquad
 E_\pi f=E_\nu[(1+\tanh u)f].
\]
这里 \(u\) 把四片的各自单端权逐点约掉。参见[原固定锚片式 (1)–(3)](../../../../scalar/mixed_paired_fixed_anchor_entropy.md)。以下允许一个由粗片读数构成的任意有界预测 \(v\)，只要求 \(v\circ\tau=-v\)。例如对有界单片向量 \(F\)，把 \((F(x_1)-F(x_2))\cdot(F(y_1)-F(y_2))\) 作奇函数截断。跨格距可取各自的读数通道，学习的规则须在验证前冻结。

定义偶函数
\[
 B(v)=\frac{\sinh v}{\sinh v\cosh v+v},\quad B(0)=\tfrac12,\qquad
 A(v)=\operatorname{sech}v+B(v)v\tanh v.
\]
令
\[
 U_d=E_\pi e^{-v},\qquad
 L_d=E_\pi[A(v)-B(v)u],\qquad
 G_d=U_d-L_d .
\]
则
\[
 \boxed{\quad L_d\le p_d\le U_d,\qquad
 0\le G_d\le
 \left(\tfrac12+\frac{2\sinh b_*}{3\sqrt3}\right)E_\pi (u-v)^2,
 \quad |v|\le b_* .\quad}                                            \tag{2}
\]
右侧的平方只用于证明预测误差的阶。直接测 \(G_d\) 时，未知的 \(u\) 只出现一次，不需要在同一个锚片上独立复测两遍。

**上界。** 交换两种接法并平均，得到
\[
 U_d-p_d=E_\nu\frac{\cosh(u-v)-1}{\cosh u}\ge0 .
\]
因此还有独立选择
\[
 U_d-p_d\le E_\pi e^{|v|}\min\{1,(u-v)^2/2\}.                         \tag{3}
\]
这里用 \(\cosh(u-v)/\cosh u\le e^{|v|}\) 和 \(1-\operatorname{sech}t\le\min(1,t^2/2)\)。若有 \(\pi(|u-v|>\eta)\le\epsilon\)，可在 (1) 用 \(e^{b_*}(\epsilon+\eta^2/2)\) 代替 \(G_d\)。若有两种上端，可取较小者。式 (3) 中的截断在真条件均值求出后使用，带噪估计直接代入一般改变不等号。

**下界。** 以 \(x=t\tanh t\) 为自变量、\(t\ge0\)，函数 \(y(x)=\operatorname{sech}t\) 的导数是 \(-B(t)\)。对 \(t>0\)，\(B'\) 的分子为 \(\cosh t(t-\sinh t\cosh t)<0\)，故 \(y\) 凸且 \(0<B\le1/2\)。在 \(t=|v|\) 取支撑直线，得
\[
 \operatorname{sech}u\ge A(v)-B(v)u\tanh u .
\]
在 \(\nu\) 下平均即得 \(L_d\)。这把[旧全局反函数估计](../../../../scalar/mixed_paired_fixed_anchor_entropy.md)移到每个粗读数上。若 \(v\) 是任意固定幅度配交换奇号，优化其幅度便回到原全局估计。

**二阶误差。** 对固定 \(v\)，令
\[
 D(t,v)=\cosh v-\tanh t\,\sinh v-A(v)+B(v)t\tanh t.
\]
上面两条逐点界给 \(D\ge0\)，且 \(D(v,v)=\partial_tD(v,v)=0,\ E_\nu D(u,v)=G_d\)。直接求导得
\[
 \partial_t^2D=2\operatorname{sech}^2 t
 [\sinh v\tanh t+B(v)(1-t\tanh t)]
 \le 1+\frac{4|\sinh v|}{3\sqrt3}.
\]
最后用 \(\max_{|x|\le1}|x|(1-x^2)=2/(3\sqrt3)\)。Taylor 与交换对称性给 (2)。两条界在 \(v=u\) 时都取等。只需下界时，\(A,B\) 只读预测的幅度，允许任何对交换不变的幅度读数。

**一次条件积分。** 按[固定锚片实验式 (1)](../../../../scalar/mixed_paired_fixed_anchor_probe.md)，保持四片不变，在半臂内部任选一层给两种接法分配系数 \(1-s,s\)。两侧的时间链接按各自产品 Haar 积分。记 \(h_s(z)=\partial_s\log W_s(z)\)，则
\[
 u(z)=\int_0^{1/2}[h_s(\tau z)-h_s(z)]\,ds .
\]
对任意内切口，重标切口之后的两份场给 \(W_s(\tau z)=W_{1-s}(z)\)，故半臂格数为偶时也可用此单切口恒等式。取均匀 \(s\in[0,1/2]\)，两次条件平衡力差的一半记为 \(Y\)，有 \(E[Y\mid z]=u(z)\)。于是 \(e^{-v}-A(v)+B(v)Y\) 的均值就是 \(G_d\)。其样本可为负，方差也可大。若条件均值偏差的 \(\pi\) 平均绝对值至多 \(\epsilon\)，下端至多再扣 \(\epsilon/2\)。有限预热本身不给这个保证。

## 3. 如何用参考盒消掉外体积依赖

可在较短深度 \(k\) 上先有半径 \(R_k\) 的初步命中，允许 \(R_k\) 随 \(k\) 增长。若某一 \(k\) 的 \(p_0\) 有正余量，且在该半径上
\[
 \limsup_{p\to\infty}\limsup_{m\to\infty}
          [U_k-U_{m,p}+G_{m,p}]<p_0-p_- ,
\]
则选定这一个 \(k,R_k\) 后便适用 (1)。极限只沿目标提取。特别地，若共同的有界粗规则使 \(e^{-v}\) 的期望跨格距收敛，上式还需一个细端残差界。若只知两边粗读数分布的全变差至多 \(\delta\)，按最大事件概率差的定义，\(U_k-U_d\le 2\sinh b_*\,\delta\)。实际只需该单个有界观测的有符号差，粗读数之间可以有其他显著差别。

这个量词来自 OpenAI 二维 O(4) [固定参考盒比较源码第 11–95 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/assembly.tex#L11-L95)。该文先消去与盒体积成正比的标量，再对同一末端耦合、任意 \(N\ge K\) 控制两种截断的差，适用窗口 \((2M)^2\le e^{c_HK}\)。[共同好集引理第 718–749 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/comparison.tex#L718-L749)需要两边归一律的例外概率，且比较完整未归一密度。在 (1)–(3) 里，参考侧只需有界普通读数，精细到接法的误差全在目标侧。二维的指数精度和可用盒窗没有沿用。

[Claude 署名的无自旋模自举 §2.2 式 (2.5)](https://hexagonmath.org/pdf/2611.00174v1#page=9)在正权和上先逐点检验线性泛函的符号，再对未知谱求和。这里应用到交换轨道的两个端点，检验的是 \(\operatorname{sech}u\) 关于 \(u\tanh u\) 的支撑直线和上方的双曲余弦。它给出全实轴证书，无需对 \(u\) 的分布作小量展开。本文的 (1)–(3) 是对 Wilson 锚片的推导。二维模变换及该论文的谱斜率对本题没有转移依据。

十月构造的 [History.partition_eq](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L223-L249) 与 [push_integral](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Push.lean#L37-L43)保存所选原盒配分。[Site 的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Site.lean#L17-L32)中四轴共用一个周期。这里的 \(n\times(2n)^3\) 是在相同裸端点另取的普通矩形。等边盒推前定理没有给这些矩形的 \(U_k-U_d\) 或 \(G_d\)。[既有粗化反例](../../../../scalar/mixed_paired_block_map.md)也说明精确匹配可见端片仍可丢掉慢的隐藏谱。

## 4. 外部压力与轴移资料的失效边界

* [Giusti–Meyer 式 (4)–(6)](https://arxiv.org/pdf/1011.2727#page=2) 给 \(Z(n,z)/Z(n)=\operatorname{Tr}(T^nU_z)/\operatorname{Tr}T^n\)。它是归一热动量的特征函数。同一动量的不同热能级在这个观测中合并，尤其不能把零动量概率当成真空概率。
* [四维 \(SU(2)\) 温度积分式 (2.14)](https://arxiv.org/pdf/1505.01106#page=6) 用热面均值减零温基准。原量要在同一有限空间将短圆与双圆相减。若记 \(f_t=\log Z(t)/(t(2n)^3)\)，则 \(S_n=16n^4(f_n-f_{2n})\)。低温体积密度趋零仍须控制乘 \(16n^4\) 后的差，特别是对数配分中依赖接法的常数。
* [Giusti–Pepe 的热熵步进式 (9)](https://arxiv.org/pdf/1403.0360#page=2) 在不同轴移的应力期望比中消去共同 \(Z_T\)，模拟针对四维 \(SU(3)\)。[Giusti–Meyer 式 (5.5) 后](https://arxiv.org/pdf/1211.6669#page=14)以及 [Meyer 式 (3.10)、(3.13) 和结论](https://arxiv.org/pdf/0905.1663#page=10)用最轻屏蔽质量估计有限体积修正。若要在本题以此丢掉修正，必须独立证明相应温度、长宽比下的控制。给定屏蔽质量的渐近式不能提供所缺的统一下端。

**同时检验这些缺口的反例。** 在边长 \(\ell_i\) 的四环面上取 \(Z=1+\exp(-D^{-5}\prod_i\ell_i)\)。任意轴的转移均可写为 \(\Pi+e^{-D^{-5}V_\perp}(I-\Pi)\)，其中 \(\Pi\) 为两点空间上的常数投影。矩阵元严格正，最大本征值简单，四轴置换对称，所有平移可取恒等。每个 \(D\) 的热力学极限压力差为零，全部轴移比恰为一。但固定 \(P\) 先令 \(D\to\infty\)，所有 \(n\le PD/2\) 都有 \(D^{-5}8n^4\to0\) 一致成立，故 \(p_n\to1/2\) 一致成立，\(\mathcal H=\log_2P+O(1)\)。这个两态模型只检验上述正迹、对称和压力输入，未实现 Wilson 局域作用。观测若完全看不到该隐藏量，则 \(v=0,\ U_d=1\) 在所有格距相同，\(G_d\) 仍不可省。

## 5. 旧端片上的复读

采用 \(12^3\times6,\ \beta=2.299188\) 的[固定锚片档案](../../../../scalar/mixed_paired_fixed_anchor_probe.md)和[三向绕圈半迹](../../../../scalar/mixed_paired_fixed_anchor_winding.py)。在每片取三个空间绕圈半迹的横向均值之符号向量 \(F\)，用 \(v=(F(x_1)-F(x_2))\cdot(F(y_1)-F(y_2))/12\)。同一根的四段有符号积分作 \(Y\)。以下是事后诊断，误差为 24 个外根的样本标准差除以 \(\sqrt{24}\)。

| 读数 | 均值 | 工作标准误 |
|---|---:|---:|
| \(Y\) | 0.946150 | 0.524686 |
| \(L_d\) 的样本项 | 0.538015 | 0.259019 |
| \(U_d\) 的样本项 | 1.111686 | 0.075602 |
| \(G_d\) 的样本项 | 0.573671 | 0.259177 |

上端大于一允许截为一。该预测的差额过宽，无法认证起点。这里未作新采样，也没有对这 24 根给出严格覆盖。重新从原四片读取的绕圈均值与归档逐项一致，原压缩表按列读取给 \(E Y\) 的样本均值 0.9461501981257174。另以 300 组随机正矩阵 \(T=AA^\top\) 和截到 \([-1,1]\) 的交换奇预测，直接枚举四端点，核对了 (2)、(3) 与迹比。数值检查仅辅助代数证明。

在项目根目录可用以下只读片段复算表格。

~~~python
import json, math, statistics as st
from pathlib import Path
root = Path('scalar/mixed_paired_fixed_anchor_probe_data')
r = json.loads((root/'results.json').read_text())['actual_wilson']['root_records']
s = json.loads((root/'spatial_winding.json').read_text())['loop_means']
def sign(x):
    return (x > 0) - (x < 0)
rows = []
for i, (a, z) in enumerate(zip(r, s)):
    assert i == a['root']
    v = sum((sign(z[0][0][j])-sign(z[1][0][j])) *
            (sign(z[0][1][j])-sign(z[1][1][j])) for j in range(3))/12
    t, c = math.tanh(v), 1/math.cosh(v)
    b = c*t/(t+v*c*c) if v else .5
    L, U = c+b*(v*t-a['mu']), math.exp(-v)
    rows.append((a['mu'], L, U, U-L))
assert len(rows) == 24
for col in zip(*rows):
    print(st.mean(col), st.stdev(col)/math.sqrt(len(col)))
~~~
