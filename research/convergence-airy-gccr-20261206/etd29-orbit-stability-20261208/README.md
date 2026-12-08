# ETD29｜无带数参考误差、保留 holonomy 与真实奇通道

Date: 2026-12-08. Status: **PROVED-DRAFT / finite interfaces; physical dynamical gate OPEN**.

从 [ETD27 `09a6e00c`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09a6e00cb4e0a00bf80f17fb86662e703b468a88/research/convergence-airy-gccr-20261206/ETD27-SIGNED-GRAM-MULTIBAND-ORBIT.md) 开始；发布前发现并完整读取并行 [ETD28 `81ca4851`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/81ca4851a5bf88ea1d340314e6699fdade6c9683/research/convergence-airy-gccr-20261206/ETD28-CONDITIONAL-ODD-PARITY-FRUSTRATION.md)，因此本轮使用 ETD29 编号并在该提交上追加。另对独立分支 [ETD28-AUX `bd8e2cc2`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bd8e2cc2f2b584fd1ebc6f386b392125d1ef365a/research/convergence-airy-gccr-20261206/etd28-aux-axial-rs-20261208/README.md) 的 AUX5 作限定范围的解析复核，未合并其分支、未重跑其未取得的原始程序。

## 1. 本轮结论与适用范围

**发布前并行整合补记：** 分支随后推进至 `67af8842`，新增 quotient/commutator、weighted Gram remainder 和 `ETD29-ACTUAL-ROUTE-SCALE-WEAK-SOURCE` 三份成果。本包的完整标识为 **ETD29-ORBIT-STABILITY**，与同编号的实际路线/弱源稿并列，随后又读取并保留 ETD28B 取向/源合同稿，最终父提交为 `e3581554`。重合的 Gram 系数与 coherent collar 明确归属，不重复计数；短带 no-go 与有界源弱谱接口见 [LATE-INTEGRATION.md](LATE-INTEGRATION.md)。

本轮最直接的进展是：**ETD27 多带弱参考替换的误差不必随带数增长。** 在原来的实际正轨道平均测度上，线性误差可以加强为最优的无带数界。这个结论还能移植到并行 ETD28 的整个实际奇通道算子乘积，even 核、消息、边缘及外部法则均保持原样。

检测器问题没有简单的全局“存在/不存在”答案。完整横向薄带精确消去保留面元观测中的目标二阶上同调类；但一个由保留长环构成的非阿贝尔 commutator 仍然存在，并在固定有限格点的低温极限正确识别目标。它的误差上界在固定物理尺寸的连续细化路径上失效，所以不能据此关闭该路径上的无符号占有率研究。

| 接口 | ETD27 / 并行 ETD28 | ETD29 |
|---|---|---|
| 多带参考替换 | \(\sum_i\eta_i/(1-\eta_i)\) | \(\Delta(\max_i\eta_i)\)，与带数无关 |
| 六-staple Gram 响应 | \(R_e\le\min(8,8D_e)\) | \(R_e\le\min(8,4D_e/5)\)，系数最优 |
| 完整薄带后的面元检测器 | 待查几何是否仍保留目标 | 精确 F2 证书：六类映射秩 5，核恰为目标类 |
| 非线性保留检测器 | 仅一般判据 | 明确 holonomy 检测器及实际固定格点概率界 |
| 交换诊断 | 原始链接图会规范伪锁定 | 同一轨道条件下的两/四副本，精确给出 overlap 的一/二阶矩 |
| 实际奇通道 | 并行 ETD28 给出 \(\gamma\delta/8\) 损失 | 加强至 \(\gamma\delta/(2+\delta)\)，并保留无带数参考误差 |
| 真实动力学 | 占有率、符号抵消 OPEN | 仍 OPEN；现在有明确可检验的矩与局部谱判据 |

本包的完整证明在 [ALGEBRA.md](ALGEBRA.md)、[DETECTOR.md](DETECTOR.md)、[ORBIT-REPLICAS.md](ORBIT-REPLICAS.md)、[CONCURRENT-INTEGRATION.md](CONCURRENT-INTEGRATION.md) 及 [LATE-INTEGRATION.md](LATE-INTEGRATION.md)。来源、失败推断及执行记录分别见 [SOURCES.md](SOURCES.md)、[EVENT-LEDGER.json](EVENT-LEDGER.json)、[REVIEW.md](REVIEW.md)、[REPLAY.json](REPLAY.json)。

### 共同测度与源条件

所有轨道结论沿用 ETD27 的精确几何及正核分解。目标先验须在固定其他标签 \(k\) 后满足 \(\pi(0,k)=\pi(1,k)\)，公共基测度与源对每个 \(T_i\) 不变。仅有合并后的目标边缘各占一半不够。局部积分及并行 ETD28 的切片 Markov 分解还要求源避开被积分私有变量；当前安全范围是源位于两条私有接缝之外。一个跨切片的源即使中心偶，也可能破坏该分解。

\(\mu\) 表示实际强耦合保留边缘，\(\mu_{\rm ev}\) 表示 ETD27 的实际偶轨道测度。两者在完整轨道不变 sigma-field \(\mathcal I\) 上的推前相同；它们的条件类别法则不同。下文从未把相关外部边界独立抽样，也不以弱模型替换实际外部法则。holonomy 的平均能量推论单独限定为无源的合并 Wilson 测度。

## 2. 无带数的参考误差

沿用

\[
\xi_i=\frac{d_i+\rho_i}{1+d_i\rho_i},\qquad
|\rho_i|\le\eta_i<1,\qquad \eta=\max_i\eta_i.
\]

令 \(F(u)=\operatorname{arctanh}\prod_i\tanh u_i\)。其关键性质是

\[
\|\nabla F\|_1\le1.
\]

具体而言，写 \(q_i=|\tanh u_i|\)，需要且只需要

\[
\sum_i(1-q_i^2)\prod_{j\ne i}q_j\le1-\prod_iq_i^2.
\]

这个不等式由 \((1-P)(1-q)\ge0\) 的一步归纳得到。于是各带 log odds 的统一扰动只造成同样大小的总 parity log odds 扰动：

\[
\left|\operatorname{arctanh}\prod_i\xi_i-
\operatorname{arctanh}\prod_i d_i\right|
\le\operatorname{arctanh}\eta.
\]

再最大化两个相距至多 \(c\) 的 tanh 值之差，得到

\[
\boxed{\left|\prod_i\xi_i-\prod_i d_i\right|
\le\Delta(\eta):=\frac{2\eta}{1+\sqrt{1-\eta^2}}.}
\]

单带已经达到该上确界；多带可令其他因子趋近 1。因此这是统一意义下的 sharp 常数。它是经典 parity / box-plus 运算的一个直接解析应用；不声称该运算或一般信息合并思想首次出现于本项目。

特别地，

\[
\boxed{\left|b_{\rm iso}-
\mathbb E_{\mu_{\rm ev}}\!\left[s\prod_i d_i\right]\right|
\le\Delta(\eta)=\eta+O(\eta^3).}
\]

参考误差趋零只需 \(\eta\to0\)，不再要求 \(r\eta\to0\)。这改善归一化接口，没有证明实际有符号乘积本身足够小。

如果直接做占有率估计，还可以完全避免加法参考误差。设在概率至少 \(1-\varepsilon\) 的实际事件上有 \(k\) 条带满足
\(|\log(A_i/A_i')|\le L_*\)，令 \(t=\tanh(L_*/2)\)，则

\[
\boxed{|b_{\rm iso}|\le\varepsilon+(1-\varepsilon)
\left(\frac{t+\eta}{1+t\eta}\right)^k.}
\]

因此占有率版本允许固定 \(\eta<1\)。例如，仅作为条件证书的算术演示，\(\eta=1/16,L_*=\log3,k=20,\varepsilon=10^{-6}\) 会给出 \(6.43465\times10^{-6}\) 以下的界；本轮没有证明 Wilson 测度满足这些数值前提。由 ETD26 的 \(M\alpha^B/(1-\alpha)\) 型界、\(\alpha=9/32\)，选择固定目标 \(\eta\) 仍只需 \(B=O(\log M)\) 及 \(w=O(\beta\log M)\)。

## 3. 局部 Gram 响应的最优系数

对任意 \(\beta,\lambda\ge0\)，原有连续 Haar 积分给出

\[
R_e=4A(L)-\frac{A(h)}hH\cdot B,\quad
H=\beta U+\lambda B,\quad L=2\beta+4\lambda,
\]

其中 \(U=v_1+v_2\)、\(B=v_3+\cdots+v_6\)、\(A=I_2/I_1\)。利用 \(A\) 单调增加、\(A(h)/h\) 单调减少，并按 \(H\cdot B\) 的符号分情形，可以严格证明

\[
\boxed{0\le R_e\le\min(8,\tfrac45D_e).}
\]

在 \(H\cdot B\ge0\) 部分甚至有 \(R_e\le D_e/2\)，但这个系数不能推广到全域。取四个横向 staple 等于同一 \(v\)，两个纵向 staple 的和为 \(-\epsilon v\)，令 \(\epsilon=\beta^{-1/2}\)、固定 \(\lambda\)，则 \(R_e\to8\)、\(D_e\to10\)。这同时证明 \(4/5\) 最优并否定全局 \(D_e/2\) 猜测。

并行 `a7f40c59` 独立得到相同的最优系数，并给出更强的恒等式 \(D_e\le6\sum_{p\ni e}(1-W_p)\)。本轮明确归属并采用它，得到 \(R_e\le(24/5)\sum_{p\ni e}(1-W_p)\)。该结论降低局部常数，不会把端点的单面平均能量控制自动提升为整个插值区域的连通累积量控制。

## 4. 检测器：线性拓扑被擦除，非阿贝尔长环仍保留

设 \(P\) 是已积分链接，\(F_0\) 是完全不接触这些链接的面元，\(D_0\) 为保留链接到保留面元的 F2 coboundary。六个坐标 twist 类的观测映射为

\[
\Phi_P:\mathbb F_2^6\longrightarrow C^2(F_0)/\operatorname{im}D_0.
\]

对任一完整横向 X 或 Y 薄带，构造一个部分接缝翻转 cochain \(c\)，有
\(\delta c=\tau_{23}+\tau_{23}(z_*)\)，第二张 twist sheet 全部落在被擦除面元中。因此

\[
\boxed{\ker\Phi_P=\operatorname{span}(\tau_{23}),\qquad
\operatorname{rank}\Phi_P=5.}
\]

其余五个类仍由保留坐标二环面检测。若漏掉一个横向列，该列的完整 23 二环面恢复目标检测，秩回到 6。这里的结论精确针对保留面元符号的 lift 不变乘积，不能扩大成所有保留连续统计量都失去类别信息。

事实上，选择仍被保留、基点相同的两个周期环 \(P_2,P_3\)，令

\[
C=P_2P_3P_2^{-1}P_3^{-1},\qquad
D_{\rm hol}=\operatorname{sgn}\operatorname{ReTr}C.
\]

环乘以中心符号不会改变 \(C\)，局部规范变换只作共轭。因此该符号是合法的保留轨道不变量。若完整 23 平面含 \(K=N_2N_3\) 个面元，\(S_{\rm plane}=\sum(1-W_p)\)，一个显式有序的非阿贝尔格点 Stokes 恒等式给出

\[
\|C-sI\|_{\rm op}\le\sqrt{2K S_{\rm plane}},\qquad
\mathbb P_\mu(D_{\rm hol}\ne s)\le K\mathbb E_\mu S_{\rm plane}.
\]

完全平坦的两类存在 \(C=I\) 与 \(C=-I\) 的代表；后者可由 quaternion \(i,j\) 的非交换周期构造。U(1) 的两个周期总是交换，因此没有这个平坦 commutator 区分机制。这是非阿贝尔几何事实，并非禁闭判据。

对无源合并 Wilson 法则，设零 twist 先验为 \(p_0>0\)。仅用 ETD24 的 elementary Haar-cap 平均能量界及带规范重定位的平移协变性，就得到

\[
\epsilon_{\rm hol}\le
\min\!\left(1,\frac{K^2}{\beta}
\left[48+4\log(6\pi)+6\log\beta+
\frac{\log(1/p_0)}V\right]\right).
\]

固定有限格点、\(\beta\to\infty\) 时，它趋零，从而实际 \(\mathbb E_{\rm ev}\prod_i|\xi_i|\to1\)。这个固定格点结论不依赖 ETD11 的联合坏面尾界。但在固定物理尺寸路径 \(K\asymp a^{-2},\beta\asymp\log(1/a)\) 上，显示的上界不再有用；本轮不能以它排除物理路径上的无符号收缩。

相反的几何控制也保留：宽 \(w\) 的连续旋转 collar 可以连接同一保留轨道的相反类别，每个面元偏差仅 \(1-\cos(\pi/w)\)，准确的最小总 deficit 为
\(Mw[1-\cos(\pi/w)]\)。这说明逐面近乎平坦不足以强制正确解码。相同 smooth collar 已独立出现在并行 ETD28 R1；本轮对它的复核、精确常数与固定几何 Laplace 限制不重复算成独立发现。

## 5. 从原始链接交换改为精确条件轨道副本

完整轨道不变 sigma-field \(\mathcal I\) 上有

\[
g=s\prod_i\xi_i=\mathbb E_\mu[s\mid\mathcal I],\qquad
\epsilon_* =\frac{1-\mathbb E_{\rm ev}|g|}{2}.
\]

\(\epsilon_*\) 是最佳保留检测器的误差。对任一合法符号检测器 \(D\)，更有精确距离公式
\(\mathbb E_{\rm ev}|g-D|=2\mathbb P_\mu(s\ne D)\)。相应地 \(\mathbb E_{\mu_{\rm ev}}[s\mid\mathcal I]=0\)，不可把两个条件法则混为一谈。

定义真正由已积分核给出的 overlap：

\[
\chi_i=1-\xi_i^2=\frac{4K_iK_i'}{(K_i+K_i')^2},\qquad
Q_{\rm ov}=\sum_i\chi_i.
\]

它是轨道不变量，其整个联合分布在 \(\mu\) 与 \(\mu_{\rm ev}\) 下相同，而且

\[
|b|\le\mathbb E_{\rm ev}e^{-Q_{\rm ov}/2}.
\]

固定一个实际不变量 \(\mathcal I\)，选轨道代表后，中心通道 \(\varepsilon_i\) 的条件分布恰为

\[
\mathbb P_\mu(\varepsilon\mid\mathcal I)
=\prod_i\frac{1+\varepsilon_i\xi_i^0}{2}.
\]

这是有限轨道标签在固定外部不变量后的条件独立性；Wilson 薄带及其外部场没有独立化。取四个同一 \(\mathcal I\) 下的条件独立副本，以 \(N_{12}\)、\(N_{34}\) 记录中心通道不一致数，则

\[
\boxed{\mathbb E[2N_{12}\mid\mathcal I]=Q_{\rm ov},\qquad
\mathbb E[4N_{12}N_{34}\mid\mathcal I]=Q_{\rm ov}^2.}
\]

通道重标记不改变它们；比较对象是已完成连续积分的相对核。它们不允许分别随机规范变换各副本后再声称仍固定于同一个轨道。

若在实际法则上证明 \(\mathbb E Q_{\rm ov}\ge u>0\)、\(\mathbb E Q_{\rm ov}^2\le v\)，则对 \(0<\theta<1\)，

\[
\boxed{|b|\le1-
\frac{(1-\theta)^2u^2}{v}
\left(1-e^{-\theta u/2}\right).}
\]

这给出一个有限收缩条件，但尚未给出所需实际矩估计；得到某个小于 1 的常数，也未必达到后续空间延伸所需的数值阈值。只控制第一矩不够：本包的严格正核稀有环境反例满足 \(\mathbb E Q_{\rm ov}\to\infty\)，同时 \(b\to1\)。因此不能用平均 overlap 大来代替高概率占有率。

## 6. 接入并行 ETD28：真正的有符号路线

令 \(Q_i\) 为 ETD28 真实非平稳切片条件期望算子，\(T_i^\xi=Q_i\xi_i\)、\(T_i^d=Q_i d_i\)。在完全相同的正路径法则上逐路径使用第 2 节，得到

\[
\boxed{\|T_1^\xi\cdots T_r^\xi-
T_1^d\cdots T_r^d\|_{2\to2}\le\Delta(\eta).}
\]

它允许非交换算子及不同切片的实际 \(L^2\) 空间。未替换的 connectors 取 \(\rho=0\) 即可。若重新计算成弱参考的 even 核、边缘或消息，该定理不适用。

单步记 \(D=Q^*Q\)、\(B=T^*T\)、\(C=|B|\)、\(\delta_{\rm fr}=1-\iint C\)，\(\gamma\) 是实际 \(D\) 的 centered 谱隙。新的简短正核证明加强并行 ETD28 R3 为

\[
\boxed{\|T\|^2\le1-
\frac{\gamma\delta_{\rm fr}}{2+\delta_{\rm fr}}.}
\]

证明不把逐点绝对值核 \(C\) 误当成 PSD 算子。写 \(g=|f|\)、\(L=1-\langle g,Cg\rangle\)，先有 \(\gamma\operatorname{Var}g\le L\)；再将 \((g(y)+g(y')-\mathbb Eg)^2\ge0\) 对 \(D-C\) 积分即可获得所示常数。

在同一个实际两端后验中，设 \(r(x;y,y')=\xi(x,y)\xi(x,y')\)，\(a=\mathbb E_{\rm post}|r|\)、\(z=\mathbb E_{\rm post}r/a\)。则

\[
\delta_{\rm fr}=\underbrace{\mathbb E_D(1-a)}_{\delta_{\rm amp}}
+\underbrace{\mathbb E_D[a(1-|z|)]}_{\delta_{\rm phase}},
\]

\[
\delta_{\rm amp}=\mathbb E_{\rm joint}(1-\xi^2)
+\mathbb E_x\operatorname{Var}_{y\mid x}(|\xi|),\qquad
\delta_{\rm phase}=2\mathbb E_D\min(\mathbb E_{\rm post}r_+,
\mathbb E_{\rm post}r_-).
\]

这明确分开振幅损失与真实路线之间的符号抵消。即使 \(|\xi|=1\)，第二项仍可能为正。其测度是 ETD28 的实际条件切片对；不能只因为 \(\chi\) 的点态表达相同，就直接搬运另一法则下的占有率。

合并后，一个具体尚待证明的物理接口是

\[
\boxed{|b|\le
\mathbb E_{\text{actual outer}}
\exp\!\left[-\frac12\sum_i
\frac{\gamma_i\delta_i(d)}{2+\delta_i(d)}\right]
+\Delta(\eta).}
\]

如果 full even gap \(\gamma_i\) 太强，可以使用已作限定复核的 AUX5 局部谱判据
\(\|MD^mM\|\le1-\zeta\)。其 trace 是带回返核的积分，能够看到低概率慢模；它不是普通的平均占有率。实际 \(\gamma_i\) 或 \(\zeta_i\) 仍未建立。四循环参考比较也必须支付 \(\Delta(\eta)\operatorname{Tr}D^2\)，不能丢弃闭路径总质量。

### 发布前接入有界源 weak Poincare 的进一步加强

并行 `67af8842` 将稀有慢模质量作为显式余项保留。本轮在同一实际桥上证明：若对 0<=g<=1 有 Var(g)<=s E_D(g,g)+omega，s>=1，则对 |f|<=1，

\[
\|Tf\|_2^2\le
\left(1-\frac{\delta}{s(2+\delta)}\right)\|f\|_2^2
+\frac{\omega}{s}.
\]

若实际选中长带满足 omega_i<=zeta delta_i、zeta<1/3，并在失败概率至多 epsilon 的外部事件之外有 sum delta_i/[s_i(2+delta_i)]>=A，则整体参考替换后

\[
\boxed{|b|\le\varepsilon+(1-\varepsilon)
\sqrt{3\zeta+(1-3\zeta)e^{-A}}+\Delta(\eta).}
\]

这是有界传播标记的条件收缩，不是全部 L2 源的谱隙。实际 small zeta 与 reserve A 尚未证明。并行短带结果在继承 ETD11 的条件下排除了 w²<=beta/(512 log beta) 区间的该种累积 reserve；原拟 w~beta log M 不在其排除范围内。完整证明、适用尺度和旧/新常数的精确比较见 [LATE-INTEGRATION.md](LATE-INTEGRATION.md)。

## 7. 复核、验证与未完成项

完整有限证据见 [REPLAY.json](REPLAY.json) 与四个 checker 的 JSON 输出。精确 F2/Fraction 枚举检验代数及格点关联；Bessel、quaternion 与奇通道矩阵诊断使用浮点数。数值检查不是任意体积证明，也不是完整相互作用 Wilson 模型的 Gibbs 采样。解析的一致性由证明承担。

本轮有三个同模型并行任务的交叉复核及 root 再审；这是内部研究复核，不是外部模型、独立同行或 Lean 核验证。记录五个实质障碍—来源—回攻单元，未达到此前约定的 20 个严格 ETD 循环。局部常数改善、同一结果的交叉检查、并行稿接收、重新执行和发布均未增加循环数。

当前优先 gate：**P1-MESOSCOPIC-SIGNED-WEAK-RESERVE**，保留 **P1-ACTUAL-ODD-OVERLAP-OR-SPECTRAL-RESERVE** 作为相邻接口。在足够大的固定物理尺寸、指定细化路径及最终所需源类下，证明上述 overlap 的实际占有率，或实际奇通道的局部谱 reserve / 有符号路线抵消。无需无条件要求每个固定物理尺寸上的 \(b\to0\)，但必须达到后续定理实际需要的、对格距一致的有限偏差阈值。

随后仍须支付空间延伸、完整物理源覆盖、物理时间与传递谱对应、连续极限构造。**四维相互作用 Yang–Mills 质量间隙仍为 OPEN。**
