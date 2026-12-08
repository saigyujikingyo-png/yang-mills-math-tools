# ETD30-WORD-FIBER｜实际全接缝积分、有符号源容量与非阿贝尔抵消

日期：2026-12-08。初始现场基线 `e3581554d0722292821d91de3c0fea03be494dde`；
本会话此前结果为 `a7f40c598a07e87b6ae8cca5f1bada058b23df69`。
研究期间并行分支继续发布 ETD29-ORBIT-STABILITY、ETD30-RELATIVE-REFLECTION、
ETD31-ACTUAL-LONG-HOLONOMY；本包以完整结果标识 **ETD30-WORD-FIBER** 区分，
保留其他包，不用相同轮号覆盖其数学来源。

**本轮的实质推进：构造覆盖整个目标标记的真实三接缝正积分核；建立共享生成元
交换子乘积的精确抵消和非 Haar 准入条件；把剩余动力学任务转成实际共同测度上的
有符号源矩阵与完整漏出误差。** 一系列连续正测度反例同时界定这些接口的适用范围。
有限数学结果标为 **PROVED-DRAFT**；实际 Wilson 定量准入、完整物理源覆盖、
谱匹配与连续质量间隙保持 **OPEN**。

完整推导、20 项事件账本、程序及执行记录在
[本轮计算包](etd30-word-fiber-signed-capacity-20261208/README.md)。
这里给出可独立阅读的数学主线。

## 1. 先改变研究对象：保留真实有符号响应

沿用 ETD27 的共同正测度及 \(s=(-1)^m\)。原始类别偏差
\(b=\mathbb E s\) 的混合响应为三阶累积量；交错私有链接的连续 Haar 积分
去除公共径向因子后，得到实际相对 staple Gram 响应。ETD28 的尖锐局部界
\(0\le R_e\le\min(8,4D_e/5)\) 及 ETD27 的精确多带轨道恒等式继续有效。

并行 ETD29-ORBIT-STABILITY 已把满足其同一实际偶通道合同的**整个**参考替换误差
改进为
\[
 \Delta(\eta)=\frac{2\eta}{1+\sqrt{1-\eta^2}},\qquad
 \eta=\max_i\eta_i.
\]
该误差不随带数增长。本轮直接使用实际算子时不发生这一替换；若接入其参考比较，
必须保留同一实际偶核、边缘和边界消息，并只加一次这个整体误差。

新工作保留三个层次：原始四维积分的精确表示、可严格求解的连续群通道、
尚待在实际 Wilson 法则下证明的定量准入。下述常数均注明所属层次。

## 2. 共享生成元能够产生完全的中心抵消

令 \(P,Q,R\) 独立服从概率 Haar 测度，考虑
\[
 W=[P,Q][P,R].
\]
两个交换子共享 \(P\)。以 \(n\) 表示不可约表示的维数，Schur 积分给出
\[
 \mathbb E[\chi_n(W)\mid P]
 =\frac{\chi_n(P)^2\chi_n(P^2)}{n^2},
\]
进而有完整表示恒等式
\[
 \boxed{\mathbb E\chi_n(W)=
 \begin{cases}n^{-2},&n\text{ 为奇数},\\0,&n\text{ 为偶数}.
 \end{cases}}
\]
因此输出分布严格中心偶。对任意共同非负可测 terminal \(F\)，只要两项之和有限且
非零，
\[
 \int F(W)\,d\mu=\int F(-W)\,d\mu.
\]
此处允许非中心函数 \(F\)，因为结论针对完整输出测度。方向必须保留：
\([P,Q][P^{-1},R]\) 反而具有单交换子的分布。
证明及方向对照见 [W1](etd30-word-fiber-signed-capacity-20261208/WEIGHTED-WORD-CHANNEL.md)。

### 2.1 一类非 Haar 权重仍精确抵消

设 \(P\) 的中心密度只依赖
\(x=\operatorname{Re}(P^2)\)，记为 \(a(x)\)。若
\[
 a(x)=a(-x),
\]
同一共享词的输出仍严格中心偶。这里的反射是共轭角反射，\(P\mapsto-P\) 本身并不
改变 \(x\)。更一般地，若
\[
 \left|\log\frac{a(x)}{a(-x)}\right|\le\Lambda,
\]
则所有共同 terminal 的归一化偏差满足
\[
 \boxed{|b_F|\le\tanh(\Lambda/2).}
\]
例如 \(a(x)=\exp(Kx^2)\) 对任意有限 \(K\) 都精确抵消。
证明使用全维 Chebyshev 恒等式与正积分比较，无表示截断。
见 [A1](etd30-word-fiber-signed-capacity-20261208/ANGLE-PAIRING.md)。

另一可精确求解的族为
\[
 a_\epsilon(P)=1+\epsilon\chi_3(P),\qquad -1/3\le\epsilon\le1.
\]
其输出为 \(p_\epsilon=r^++\epsilon r^-\)，其中
\(r=\mathcal L(-X^2Y^2Z^2)\)，\(X,Y,Z\) 独立 Haar；完整 terminal 容量恰为
\(|\epsilon|\)。特别地，光滑有界中心偶权重 \(a_1=\chi_2^2\le4\) 的容量仍为一。
这确定了需要控制的中心偶输入模式，见 [W2](etd30-word-fiber-signed-capacity-20261208/WEIGHTED-WORD-CHANNEL.md)。

### 2.2 大共轭角提供新的严格正收缩范围

当 \(P\) 在一个固定共轭类上均匀，给定 \(P\) 后两个相关共轭像独立且均匀时，
令 \(x=\operatorname{Re}(P^2)\)。本轮得到完整容量分类
\[
 \boxed{q(x)=
 \begin{cases}
 1,&0<x\le1,\\
 0,&x=0,\\
 1/3,&-1<x<0,\\
 0,&x=-1.
 \end{cases}}
\]
所以任意支持于 \([-1,0]\) 的**中心**共轭类混合都保留 \(1/3\) 界，无须配对
其角度权重。证明从真实连续 orbital 积分得到球面三角长度密度，再证明两中心方向
的密度比介于 \(1/2\) 和 \(2\) 之间；两个特殊角的零值另作精确处理。

若实际类别核具有这样的正子核，其在**实际两类别合并并带源的质量**中占比为
\(\alpha\)，则
\[
 |b|\le1-\frac23\alpha.
\]
\(\alpha\) 的物理尺度下界尚未建立。U(1) 的交换子恒为恒等元，对应容量为一；
这里确实用到了 SU(2) 非平凡共轭轨道。证明见
[A4](etd30-word-fiber-signed-capacity-20261208/ANGLE-OCCUPATION-GRAM.md)。

## 3. 需要支付的依赖，比边缘分布更细

准入不要求全部内部变量独立。词 \(W\) 忽略 \(Q,R\) 的右中央化子方向。
对这些方向执行真实 Haar 平均可精确删去不可见权重；甚至存在严格正相关密度，
其中央化子变量的条件协方差为 \(\kappa/36\)，而输出完全不变。
充分条件是给定 \(P\) 后两个共轭像
\(QP^{-1}Q^{-1}\)、\(RP^{-1}R^{-1}\) 独立均匀。

以下三个控制说明准入剩余部分不可省略。

**所有两变量边缘都正确，三元词仍可锁定。** 取独立 Haar 的 \(P,Q\)，独立连续
Wilson 变量 \(E\sim p_\eta\)，并令 \(R=PQE\)。每个有限 \(\eta\) 都给出相对于
Haar 三重积严格正的联合密度，且所有三组两变量边缘都恰是 Haar 二重积。然而
\[
 \mathbb E\operatorname{Re}W=\frac{I_3(\eta)}{2I_1(\eta)}.
\]
在 \(\eta\to\infty\) 极限，\(W\) 的分布等于 \(-H^2\) 的分布，terminal
\(e^{t\operatorname{Re}U}\) 的偏差为 \(I_1(t)/I_0(t)\to1\)。

**正确的无源角色矩，不能代替源的联合分布。** 对
\(a(P,N)=1+\kappa\operatorname{Im}(P^2)\cdot N\)，所有中心奇角色矩仍为零，
但带同一保留方向的共同正源
\(F(U,N)=1+\lambda\operatorname{Im}U\cdot N\) 给出
\[
 \boxed{b_F=\kappa\lambda/16.}
\]
将 \(N\) 一起均匀旋转可使整体实验规范协变，偏差仍然存在。
两项证明见 [A2–A3](etd30-word-fiber-signed-capacity-20261208/ANGLE-PAIRING.md)。

**大角占有率也必须连同实际 Gram 耦合计算。** 在 \(P^2=-I\) 时，正确运输后的
两个共轭轴为 \(n,m\in S^2\)，且 \(\operatorname{Re}W=n\cdot m\)。加入
\(e^{\kappa n\cdot m}\) 的严格正耦合，仍保持 \(Q,R\) 各自的完整条件 Haar 边缘，
输出容量却变为
\[
 q_\kappa=\tanh|\kappa|.
\]
这是规范不变的相对 Gram 作用。还有全 \(SU(2)^3\) 上的光滑严格正版本：
有限参数 \(\sigma=16,\kappa=8\) 时，连续求积得到大角概率约 \(0.9999574\)，
但固定有界正源 \(1+\operatorname{Re}U/2\) 的偏差约 \(0.3863268>1/3\)。
这些数值属于显式模型的诊断，相关反例由解析公式证明；它没有被认定为原四维有效核。
见 [A5](etd30-word-fiber-signed-capacity-20261208/ANGLE-OCCUPATION-GRAM.md)。

## 4. 实际四维几何：完整覆盖目标标记，同时保留混合侧面

局部加入第二个平行 23 环面会把目标 \(\mathbb Z_2\) 荷加两次而消掉。
可用的交叉组合是 \(\Sigma_{20}+\Sigma_{23}\)，它含一个目标 \(m=t_{23}\)
和一个保留标签 \(k=t_{20}\)，对应修正平坦终端
\[
 (-1)^k[P_2,P_0][P_2,P_3]=(-1)^m I.
\]
两张面共享整条 \(P_2\) 回路，且真实 03 面元仍在。这一几何检查提供了共享词的
动机，尚不足以消去远处目标类因子。

本轮进一步选取方向 \(D=\{0,2,3\}\) 的**全部周期接缝链接**作为私有集合
\[
 \mathcal R=\{(x,d):d\in D,\ x_d=N_d-1\}.
\]
记 \(V=\prod_dN_d\)、\(L=|\mathcal R|=\sum_{d\in D}V/N_d\)，以及
\[
 F_4=\frac V{N_0N_2}+\frac V{N_0N_3}+\frac V{N_2N_3},\qquad
 F_2=3L-2F_4.
\]
全部 incident 原始面元中，恰有 \(F_2\) 个包含两个私有链接，\(F_4\) 个包含四个；
所有六类标准 twist stacks 都在这个 incident 集合中。目标 \(t_{23}\) 因而被完整
覆盖，先前远处 untouched torus 的阻碍解除。

固定保留构型 \(z\)，把三条基点 winding holonomy 作为 \(P,Q,R\)，其余私有链接
记作 \(\eta\)。Haar 换元严格给出
\[
 dU_{\mathcal R}=dP\,dQ\,dR\,d\eta,
\]
以及包含全部原始作用和合法源的真实正核
\[
 \boxed{K_{h,m}(P,Q,R;z)=
 \int \Phi(U_{\mathcal R},z,h,m)
 \exp\!\left[\beta\sum_{p\cap\mathcal R\ne\varnothing}
       (-1)^{t(h,m)_p}\operatorname{Re}U_p\right]d\eta.}
\]
所有保留作用、标签先验及外部源继续进入 \(Z_m\)。这完成了实际全目标积分核的
构造；其权重下的 \(P,Q,R\) 联合法则需要另外估计。

### 4.1 全部内部积分以后，纤维权重仍然真实存在

在合法保留构型 \(z=I\)、零其他标签处，\((P,Q,R)=(I,I,I)\) 与 \((I,i,j)\)
有同一个共享词 \(W=I\)。第二组却有 \([Q,R]=-I\)。离散有序 Stokes 估计给出
\[
 \sum_{p\in\Sigma_{03}}(1-\operatorname{Re}U_p)
 \ge \frac{2}{N_0+N_3-1}.
\]
因此在固定有限几何的 \(\beta\to\infty\) 下，两组**已积分**核之比趋零。
结合坏点处词映射的满秩导数 \(\operatorname{diag}(2,2,4)\)，还能排除几乎处处
\(K=g(W)\) 的可测因子化。此处控制到了积分之后的核，混合 03 作用没有自行消失。

同一真实核还给出正共同子核 \(\int\min(f_+,f_-)d\eta\)。若完全暴露私有变量，
其合并质量 \(c\) 与归一化 Hellinger affinity \(\rho\) 在该固定几何冷极限满足
\[
 \lim_{\beta\to\infty}-\beta^{-1}\log c
 =\lim_{\beta\to\infty}-\beta^{-1}\log\rho=N_0N_1.
\]
显式小球熵误差随体积增长，所以上式没有被推广成固定物理尺寸细化路径的概率结论。
一个集体 twist-eater Haar 变换也已实算：相干外部场的原始最坏作用价格恰为
\(2\beta F_4\)，各向同性时为 \(6\beta N^2\)。

上述表示、积分后的反例及尺度账本见
[WG4–WG5](etd30-word-fiber-signed-capacity-20261208/GEOMETRY-CONTINUATION.md)。
它们把当前任务定位到真正的积分纤维和有符号抵消，尚未给出物理尺度收缩。

## 5. 新的实用接口：实际有符号源矩阵

对完整实际共同测度 \(\nu\)，选定合法源变量 \(Y\) 的有限振幅基
\(\phi_1,\dots,\phi_d\)，定义
\[
 B_{ij}=\mathbb E_\nu[\overline{\phi_i}\phi_j],\qquad
 A_{ij}=\mathbb E_\nu[s\,\overline{\phi_i}\phi_j].
\]
所有共同非负源 \(F=|\sum_jc_j\phi_j|^2\) 的偏差均为同一 Rayleigh 商：
\[
 b_F=\frac{c^*Ac}{c^*Bc}.
\]
因此有精确等价
\[
 \boxed{\forall F\text{ 属于该源空间},\ |b_F|\le q
 \quad\Longleftrightarrow\quad -qB\preceq A\preceq qB.}
\]
\(\ker B\subseteq\ker A\)，所以零质量方向可按实际共同零空间商掉。
此处没有分别除以稀有类别质量。矩阵可以通过真实协方差响应估计，误差也能以
Loewner 不等式直接加入。

对于上面的连续模型 \(p_\epsilon\)，完整 fundamental 源空间
\(\operatorname{span}_{\mathbb C}\{1,\operatorname{Re}U,\operatorname{Im}U_1,\operatorname{Im}U_2,\operatorname{Im}U_3\}\)
有精确容量
\[
 \boxed{q_{\mathrm{fund}}=\frac{3|\epsilon|}{4\sqrt{10}}<\frac14.}
\]
即使 \(\epsilon=1\) 的无限源容量为一，这个包含全部 fundamental 矩阵元的空间仍
严格收缩。有理数 \(q=1/4\) 可用主子式 \(1/576\) 认证。相同源分辨率的 U(1)
交换子控制已可精确识别中心符号，容量为一。

这个正例给出具体检验目标；它的矩阵值还不是原四维 Wilson 的矩阵值。若源依赖
保留外部量 \(z\)，必须用条件矩阵 \(A(z),B(z)\)，或把所需外部函数纳入基。
证明与准入误差见 [W4](etd30-word-fiber-signed-capacity-20261208/WORD-CONTINUATION.md)。

## 6. 直接传播整个有符号矩阵，并支付完整漏出

令 \(T_i:H_i\to H_{i-1}\) 为已正确分解的实际条件奇通道，所有 \(H_i=L^2(\pi_i)\)
使用相容的真实边缘。取实际等距源框架 \(U_i\)，选有限矩阵 \(\widehat A_i\)，并证明
\[
 \|T_iU_i-U_{i-1}\widehat A_i\|\le\rho_i.
\]
精确伸缩恒等式给出
\[
 \boxed{\|T_1\cdots T_rU_r\|
 \le\|\widehat A_1\cdots\widehat A_r\|
 +\sum_{i=1}^r\rho_i\|\widehat A_{i+1}\cdots\widehat A_r\|.}
\]
空后缀范数为一。完整小矩阵乘积保留非正规传播中的抵消。
例如严格正 lifted law 可实现 \(\|T\|=\alpha\) 而 \(T^2=0\)，逐步取范数会丢失这项信息。

对精确压缩 \(A_i=U_{i-1}^*T_iU_i\)，完整漏出由
\[
 C_i-A_i^*A_i\succeq0,\qquad C_i=U_i^*T_i^*T_iU_i
\]
计量；\(C_i\) 必须包含整个输出空间。正文给出实际非正交 Gram 数据、预条件、
矩误差与有限乘积范数的完整认证预算。附带的精确有理数例得到约 \(0.00500573\)
的上界，对应的逐步范数积是 \(0.9801\)。这是所列有限法则的认证，实际 Wilson
矩数据及严格误差界仍待证明。

另有有界源慢谱容量和三矩最优包络两条互补接口，它们显式保留稀有慢模的实际质量。
在真实产品偶 cap 下，独立 Wilson 列的全局奇范数等于最大单列奇范数；全局中心偶的
相关 cap 可以把列锁成有效 \(M\beta\) rotor，因此产品 cap 假设须由实际法则支付。
详见 [DS1–DS3](etd30-word-fiber-signed-capacity-20261208/DIRECT-SIGNED.md)、
[DS4](etd30-word-fiber-signed-capacity-20261208/DIRECT-CONTINUATION.md)。

## 7. 完整物理源覆盖仍有一个不可省略的量词

本轮给出两类精确控制，防止把有限源认证升级过头。

第一，在同一个 \(p_1=r\) 连续 SU(2) 模型中，取
\[
 f_N(U)=\left(\frac{1+\operatorname{Re}U}{2}\right)^N,
 \qquad F_N=|f_N|^2.
\]
其源重加权 Haar 变量精确为 Beta 分布，并有
\[
 \boxed{1-b_N=
 \frac{4\log2}{\log N+\gamma+3\log2+O((\log N)/N)}.}
\]
每个固定有限表示块都严格收缩，但随着源分辨率增长，其最优常数趋于一。
令 \(\epsilon(a)=1-a\) 还可让所有有限 \(a>0\) 的内部权重严格正，同时保留这个
量词障碍。见 [W5](etd30-word-fiber-signed-capacity-20261208/WORD-CONTINUATION.md)。

第二，对任意指定的有限 \(L^2(SU(2))\) 源集，Hobby–Rice 机制可构造中心奇
\(w=\pm1\)，与这些源完全正交。严格正核
\[
 k_\alpha(u,v)=1+\alpha w(u)w(v),\qquad 0<\alpha<1,
\]
保持 Haar 真边缘；所有已测源的压缩矩、完整图像 Gram 乃至任意正时间的源相关
都与完全混合核一致，而完整奇范数为 \(\alpha\to1\)。对有限 Peter–Weyl 截断，
还有光滑正核版本。它是有限统计的通用推断反例，不是四维 Wilson 作用的反例。

可用的修复是给出完整实际 \(L^2\) 源尾预算，或者对稠密递增源空间证明一个
共同的严格收缩常数，并保持格距、空间延伸、时间及源维数的统一量词。
见 [DS5](etd30-word-fiber-signed-capacity-20261208/DIRECT-CONTINUATION.md)。

## 8. 本轮真正完成的 20 项回攻

四条关联链各五项；其失败估计、实际读取来源、回攻结果和下一障碍均有独立记录。
同一个共享词发现只在 W1 计一次。复核、重跑、常数勘误、并行接收和发布均不加次数。

| 链 | 五项真实事件 |
|---|---|
| W1–W5 | 共享词方向；非 Haar 中心偶模式；中央化子纤维；实际源矩阵；渐浓源量词障碍 |
| A1–A5 | 共轭角反射；两两 Haar 三元反例；共同方向源；大角容量分类；残余 Gram 耦合 |
| WG1–WG5 | 单目标拓扑荷；真实侧面作用；辅助 handle 补偿；全接缝实际核；正 overlap 与变换价格 |
| DS1–DS5 | 实际 cap 张量化边界；有界源慢谱与漏出；三矩包络；完整矩阵后缀认证；不可见慢模 |

事件与来源见 [账本入口](etd30-word-fiber-signed-capacity-20261208/EVENT-LEDGER.json)。
使用的是 root 与三个同模型任务的并行研究和范围交叉核对；未进行外部独立模型审稿、
Lean 验证或完整相互作用 Wilson Gibbs 抽样。三家实验室公开方法资料的实际重开与
旧资料复用分别记录，不把资料阅读称作调用相应模型。

八个检查程序的实际退出码、环境、输入代码哈希、原始 stdout/stderr 见
[CHECKS.json](etd30-word-fiber-signed-capacity-20261208/CHECKS.json)。
精确整数/有理数计算与浮点积分、Haar 参考抽样分开列出。它们辅助核验明确公式，
不替代全参数解析证明。

## 9. 下一条严格主门

**P1-ACTUAL-WORD-FIBER-SIGNED-CAPACITY**：在足够大的固定物理几何及规定的细化路径上，
对上述真实全目标积分核或合法的实际薄带分解，证明所需物理源的共同有符号矩阵
\(-qB\preceq A\preceq qB\)，并支付相应外部依赖、完整漏出与源尾误差。
也可证明一个实际质量足够大的、源相容的共轭像正子核。

本轮已经把全目标几何、不可见纤维、存活 Gram 耦合、有限源收缩和完整源量词分别
具体化。真正的非微扰输入集中在这些**实际**矩阵/纤维的定量估计上。
并行 ETD31 的长回路 Haar 化和残余 complement 熵门与此相容；其完整微观
complement 的 detour decoder 不自动适用于本包全部周期接缝的擦除。

目标仍是先取得适当大固定物理尺寸上足够小、对格距一致的类别偏差，随后完成
空间延伸、完整物理谱与连续极限。四维 Yang–Mills 质量间隙尚未证明。
