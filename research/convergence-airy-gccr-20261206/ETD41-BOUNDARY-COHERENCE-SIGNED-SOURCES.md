# ETD41-BCV｜边界荷相干、实际联合试探态与 Gram 遗漏的有符号源

2026-12-09。接续 ETD39 的真实热尺度边界荷结论，并完整保留并行 ETD40-PKR、ETD40-BDR。起始共享头为 `e1a424c19cc205fcf4473c560eec08178b52f046`；完成前已合入 `d40e0478e61623c76158b1da538c68f610002103`。

**本轮实质推进：构造并验证了能够恢复实际真空 Rayleigh 分母的连续群相干试探态；证明了正确的全部边界荷概率仍不足以保证这一分母；在保留全部相邻相互作用的薄条模型中，给出了随长度增长的相干范围构造；并为一族实际非阿贝尔手征源支付了条件方差下界。**

这些结论各有严格范围。原始四维结果继承 ETD39/SD5 的未独立审计条件；可构造的完整谱收缩目前在指定小图、薄条的有序极限或填充树状图上。**固定正物理时间、真实四维增长格点的完整非真空收缩仍 OPEN。**

[完整证明与数据包](boundary-coherence-20261209/README.md) · [逐项去重账本](boundary-coherence-20261209/EVENT-LEDGER.json) · [并发接入](boundary-coherence-20261209/CONCURRENT-INTEGRATION.md) · [检查与复放](boundary-coherence-20261209/CHECK-RECORD.md) · [尚缺输入](boundary-coherence-20261209/OPEN-INPUTS.md)

## 一、先跟进另一边：哪些成果合并，哪些不重复计数

ETD40-BDR 已证明原始链接切口上的联合秩障碍，并通过双平面切口的生成树 Haar 积分，把适用增长路径上的必要指数加强到接近 `beta^s`。它还构造了共享边双面元的相关紧群试探态，实际 Rayleigh 比在冷极限趋于一。其证明与本侧 DT1、IR3 实质重合。

因此本轮保留这两项的独立推导和验证，但 **DT1、IR3 都计零新增**。另一边更强的联合秩定理继续作为共享输入；不将其改写为本轮成果。ETD40-PKR 的正原生核、残差矩与相对框架成果同样保留，不能因为本轮也做单面元区间计算就声称首次认证该图。

本轮共有 **12 个完成的障碍—原文—回攻过程，去重保留 10 个新增返回**。另有一个相对轴候选在原文回攻前因已有结果而撤回。既定目标20，**仍缺10，未完成20**。同团队审读、执行次数、数值参数点、直接推论、三实验室公开资料刷新和发布都计零。

## 二、BC1：真实连续群的显式热核真空试探

取完整四链接、一个磁面元的 SU(2) 方形图。全部连续 Haar 积分和 Gauss 约束后，物理空间为完整类函数空间，正交基为特征标 `chi_n`。记

\[
c_n(\beta)=\frac{I_{n+1}(\beta)}{I_1(\beta)},\qquad
m(U)=e^{-\beta(1-\operatorname{Re}U)/2},
\]
\[
A=mK^4m,\qquad G=K^2m^2K^2.
\]

两者具有同一实际 Perron 根。移除的只有共同标量；空间磁作用仍在。真实 Gram 矩阵有精确连续公式

\[
G_{nm}=c_n^2c_m^2e^{-\beta}
\left[I_{|n-m|}(\beta)-I_{n+m+2}(\beta)\right].
\]

我们直接指定完整试探态，不调用未知真空：

\[
v_{\beta,s}=Z_{\beta,s}^{-1/2}
\sum_{n\ge0}(n+1)e^{-s n(n+2)/\beta}\chi_n,
\qquad s>0.
\]

这是紧群热核波函数。Hall 的热核相干态定义提供构造来源；实际 Wilson 宽度、归一化与下式由本轮计算，完整小图冷谱为继承输入。

\[
\boxed{\lim_{\beta\to\infty}\langle v_{\beta,s},Gv_{\beta,s}\rangle
=\left[\frac{s}{(s+1)(s+2)}\right]^{3/2}.}
\]

最优宽度恰为 `s=sqrt(2)`。通过完整 Haar 图表的 Hilbert–Schmidt 极限和全局热核尾控制，得到

\[
\frac{\mu_v}{\lambda_0}\to1,
\qquad
\frac{\|P_{v^\perp}GP_{v^\perp}\|}{\mu_v}
\to(3-2\sqrt2)^2\simeq0.029437.
\]

所以 ETD39 的分母失败在这个实际模型中可以修复。它需要热尺度荷的**正确相干叠加**，不能只扩大一个零荷试探空间。

### 全表示尾的有理数验收

本轮另以整数试探系数、正 Bessel 级数、向外有理数舍入和解析全尾，执行两个完整连续谱证书：

| beta | 仅用于计算的核心截止 | 严格接受结果 |
|---:|---:|---|
|16|40|完整 `lambda1/lambda0<1/20`，完整消元残差除以实际试探 Rayleigh 也小于1/20|
|64|80|同上|

截止外没有被删除：`0<=G<=diag(c_n^4)<=I` 给出

\[
\operatorname{Tr}G^2-\operatorname{Tr}\!\bigl[(PGP)^2\bigr]
\le2\sum_{n>R}c_n^4.
\]

实际接受门为严格有理数不等式

\[
\left(1+\frac1{400}\right)\mu_{\rm lower}^2
-(\operatorname{Tr}G^2)_{\rm upper}>0.
\]

任何浮点特征值都不参与接受判断。这是指定单面元图的完整连续谱认证，**不是四维周期格点或电中心全扇区认证**；也不宣称优于并发 MN1 的原生核证书。

另列浮点诊断，说明构造改善的量级：

| beta | 零荷试探 Rayleigh/真实 Perron | 热核相干试探 | 同一荷概率完全去相干后 |
|---:|---:|---:|---:|
|4|0.737233|0.994808|0.577134|
|16|0.151899|0.999735|0.256858|
|64|0.021170|0.999984|0.127758|
|256|0.002717|0.999999|0.063796|

表中数字不替代区间证书。证明见 [BC1](boundary-coherence-20261209/root/BC1-ACTUAL-HEAT-DRESSED-VACUUM.md)。

## 三、BC2、IR1、IR2：全荷概率正确，仍可能完全错过真空

### 1. 单面元：相干宽度必须达到热尺度

对完整特征标空间的任意密度算子 `rho`，定义

\[
C_{l_1}(\rho)=\sum_{n\ne m}|\rho_{nm}|,\qquad
\kappa_\beta=e^{-\beta}I_0(\beta).
\]

精确对角界 `G_nn<=kappa_beta` 和正性给出

\[
\boxed{\operatorname{Tr}(\rho G)
\le\kappa_\beta[1+C_{l_1}(\rho)].}
\]

因此，即使保留**真实真空的全部荷概率**，完全去相干后的 Rayleigh 比仍为 `O(beta^(-1/2))`。如果只允许 `|n-m|<=w` 的非零相干项，则

\[
\frac{\operatorname{Tr}(\rho G)}{\lambda_0}
\le\frac{(2w+1)\kappa_\beta}{\lambda_0}.
\]

`w=o(sqrt(beta))` 仍失败。所需条件涉及荷之间的相干宽度，而非仅仅荷的最大值。这个必要条件有 U(1) 对应，不能用作禁闭判据。[BC2](boundary-coherence-20261209/root/BC2-THERMAL-CHARGE-COHERENCE-COST.md)

### 2. 原始四维模型：只改变中心相位，就能摧毁实际 Rayleigh 储备

令 `Z_x` 为切换顶点的部分中心旋转。它在边界荷 `m_x` 上作用为 `(-1)^(m_x)`，保持完整联合荷概率和全局电中心扇区，同时翻转一个真实跨界面元的半迹。

继承 ETD39 的完整窗口占有输入后，原始实际算子满足

\[
\|F_\eta Z_xF_\theta\|
\le\sqrt{\frac{C_*}{\beta}}
(\eta^{-1/2}+\theta^{-1/2}).
\]

对每个单位 `psi in F_theta`，谱分裂给出

\[
\boxed{\frac{\langle Z_x\psi,GZ_x\psi\rangle}{\lambda_0}
\le2\sqrt{\frac{2C_*}{\beta}}+
\frac{2C_*}{\theta\beta}.}
\]

特别地，真实真空与它的中心相位旋转拥有同一联合荷律，Rayleigh 比却分别为1和趋于0。若仅接受真空平均曲率估计，则只能推出真空重叠小；上面的 Rayleigh 结论还需要完整低谱窗口输入，不能省略。[IR1](boundary-coherence-20261209/ir_obstruction/IR1-SAME-CHARGE-PHASE-FAILURE.md)

在原始环面上选择 `b` 个可分别翻转所选跨界面元的顶点。对所有完全丢失这些奇偶相干的密度算子，有

\[
\boxed{\sup_{[\rho,Z_i]=0}
\frac{\operatorname{Tr}(G\rho)}{\lambda_0}
\le\min\{1,2^{-b}+3(C_*/\beta)^{1/3}\}.}
\]

这里允许任意热尺度荷、任意内部重数及每个奇偶块内的全部关联；没有使用边界顶点独立性。[IR2](boundary-coherence-20261209/ir_obstruction/IR2-COLLECTIVE-PARITY-COHERENCE.md)

## 四、BC3 与并发 BDR：应保留什么，应该压缩什么

把完整方形的四条原始链接分成两条二链接路径。特征标恒等式给出：若 `v=sum a_n chi_n`，其平方 Schmidt 值为

\[
\frac{|a_n|^2}{(n+1)^2},\qquad\text{重数 }(n+1)^2.
\]

对上面的热核试探态，每个平方 Schmidt 值正好为

\[
Z^{-1}e^{-2s n(n+2)/\beta},
\qquad\text{重数 }(n+1)^2.
\]

固定非平凡保真阈值所需的最优原始路径 Schmidt 秩满足

\[
R_\varepsilon(v_{\beta,s})\asymp\beta^{3/2}.
\]

由试探态与真实 Gram 真空的范数收敛，这个固定误差秩量级也传给**真实单面元真空**。`sqrt(beta)` 个荷标签并不等于 `sqrt(beta)` 个原始 Schmidt 分量。U(1) 的对应量级为 `sqrt(beta)`，差异来自 SU(2) 的表示重数。[BC3](boundary-coherence-20261209/root/BC3-ACTUAL-VACUUM-SCHMIDT-COST.md)

原始四维窗口的一般 `beta^(s/2)` 障碍与本侧 IR3 重合，归入并发 BDR；更强的双平面 `beta^(s-o(s))` 障碍也保留。它们约束的是**原始链接切口的普通 Schmidt 展开**。精确 Gauss 单态可由规范对称算法编码，不能据此否定单态已经保留后的重数张量压缩。真正还缺的，是这些重数和相位在实际跨界磁演化下的相对残差。

## 五、DT2、DT3：全相邻耦合薄条中的构造与失败边界

新的增长图检验采用一格宽、`b` 个方形的开薄条，共 `3b+1` 条原始链接。每两个相邻面元共享一条原始链接，全部磁面元和动能因子保留。

在**每个固定 b** 的完整冷极限，真实 Haar 积分给出协方差

\[
\Sigma_b=(4I-A_b)\otimes I_3,
\]

其中 `A_b` 是路径邻接矩阵。真空精度矩阵为

\[
S_b=\tfrac12\sqrt{I+4(4I-A_b)^{-1}}.
\]

用其正 Stieltjes 表示构造范围 `L` 的多项式 `S_b,L`，得到

\[
\|S_b-S_{b,L}\|\le C_0 2^{-L-1},
\qquad C_0=(\sqrt3-1)/2.
\]

这些系数定义全局光滑、规范不变且有真实紧群尾控制的试探势。相对 holonomy 的树运输保留；“范围”指带共同根的面元坐标，不能省略运输器后声称原始链接独立。上述冷极限中的全波函数平方保真度满足

\[
1-F_{b,L}\le3bC_0^2 4^{-L-1}.
\]

选择 `L(b)=O(log b)` 后，实际 Gram 映射与完整谱压缩给出

\[
\boxed{\sup_{b\ge1}\limsup_{\beta\to\infty}
\frac{\|P_{v^\perp}G_{\beta,b}P_{v^\perp}\|}
{\langle v,G_{\beta,b}v\rangle}
\le(2-\sqrt3)^2+\frac17<0.215.}
\]

**sup 在固定 b 的 limsup 外面。** 没有证明可交换二者，也没有可供实际细化路径使用的统一 `beta_0(b)`。

这次同时证明了同一构造族的失败边界。若把 `L` 固定不变，实际 Gram 试探的冷极限 Rayleigh 比为

\[
R_{G,b,L}=e^{-c_Lb+o(b)},\qquad c_L>0,
\]

而真实完整非真空谱比仍有一致上界 `(2-sqrt(3))^2`。因此固定范围试探的消元证书发散。这是保留相邻耦合的实际图族结论，区别于并发 BDR 中仅共根、单元可分离的对照；但它只排除这个明确构造族的固定范围，不排除所有有限范围方法。[DT 证明](boundary-coherence-20261209/dressed_trial/RESULTS.md)

薄条具有横向边界带来的正尺度，U(1) 也通过相应构造。因此它验证了相干真空修复，尚不能解释四维非阿贝尔红外质量。

## 六、SV1、SV2：完整 pair-Gram 仍会丢失真实手征物理源

在明确指定的连续 SU(2) 填充树状图上，`M` 个有磁面元的方形通过原始桥边连接，真实连续桥积分和共同 Gauss 投影均保留。该图本来没有单元间的额外磁面元，不能视作已经支付了四维交叉面元的模型。

令 `Phi(U)` 为真实单元 Doob 算子的归一化自旋一三重态，特征比为 `r_beta`。对三元组 `I={i,j,k}`，定义真实物理源

\[
f_I=\frac1{\sqrt6}\det\bigl(\Phi(U_i),\Phi(U_j),\Phi(U_k)\bigr).
\]

这 `binom(M,3)` 个源正交、中心化并满足 Gauss 约束。精确桥积分给出

\[
P_M f_I=r_\beta^3c_2(\beta)^{L(I)}f_I,
\]

其中 `L(I)` 是连接三单元的最小桥子树边数。进一步，对**整个无限维反演奇物理扇区**，有

\[
r_\beta^3c_2(\beta)^2\le q_{M,-}\le q_\perp(\beta)^3,
\qquad
\sup_{M,\mathcal T}|q_{M,-}-(3-2\sqrt2)^3|\to0.
\]

如果只观察所有标量部分和全部向量 pair-Gram，实际条件期望恰为

\[
\mathcal C_{\rm Gram}=\frac{I+\mathcal I}{2},
\]

其中 `mathcal I` 同时把各 holonomy 反演。Gram 将三维正交群轨道识别为一个，而真实 SU(2) 共轭只给 SO(3) 旋转；相对取向符号被抹去。于是上述全部手征源被精确消去，完整遗漏传播范数为 `q_(M,-)^N`。旧的“Gram 忘记取向”代数警告计零；本轮新增的是它的实际 Gauss、Perron 和完整谱权重。[SV1](boundary-coherence-20261209/source_variance/SV1-ACTUAL-CHIRAL-GRAM-SECTOR.md)

对这些源的任意相干组合 `f`，将其准入到真实双副本差源 `J_2 f`，得到实际条件源方差下界

\[
\boxed{\mathcal E_N(J_2f)\ge
\left[1-r_\beta^{6N}
-\frac{M^3e^{12\beta}}{81r_\beta^6}t_{\beta,N}^{M}\right]\|f\|^2.}
\]

这里的 `t_(beta,N)` 是同一真实律下的类观测匹配亲和度。价格 `M^3 e^(12beta)` 来自完整源投影对角，不是对一个源估计后直接推广到所有线性组合。对固定原始传播步数 `N`，还证明了大 beta 下的显式 `t_(beta,N)<=t_N*<1`。[SV2](boundary-coherence-20261209/source_variance/SV2-ACTUAL-CHIRAL-SOURCE-VARIANCE.md)

这提供了一个实际 Wilson 图族上的正例：无符号匹配趋于锁定时，收缩可以由同一真实测度中的有符号条件源变化承担。**它只覆盖指定的手征源空间，不能推广为所有物理源。** 更关键的是，`-log t_N*` 随 `N` 指数衰减；在 `N~t/a` 的物理时间尺度，所需单元数量过大。这个显式价格正好指出尚未跨过的红外障碍。

## 七、IR4：相干修复仍需通过无质量对照

在完整可逆 Gaussian 转移中，取真空 `Omega` 及模长完全相同的试探 `Omega exp(i x^T A x/2)`。精确假设为 `Sigma>0`、`R=R^T`、`0<R<I`、`[Sigma,R]=0` 和 `A=A^T`；相位矩阵 A 可以不与动力学矩阵对易。令 `B=Sigma^(1/2) A Sigma^(1/2)`，则

\[
\mu_\tau(A)=\det(I+K_\tau K_\tau^*)^{-1/2},
\quad K_\tau=(I+R)^{1/2}B(I-R)^{1/2}.
\]

当真实对照有固定谱隙且 `||B||` 一致有界时，维数一致的正 Rayleigh 储备要求总平方相位预算 `||B||_F^2` 有界。每个方向各有一个很小但固定的相位误差，仍会造成随模式数指数衰减的分母。

另一方面，取趋零频率的 Maxwell/Gaussian 软模，即使模长和相位都正确，其完整中心化源的固定物理时间损失仍可趋于零。因此，**修复真空分母之后，还必须单独证明真实非阿贝尔作用消除了软物理源**。Gaussian 对照不能替代该输入。[IR4](boundary-coherence-20261209/ir_obstruction/IR4-QUADRATIC-PHASE-BUDGET.md)

## 八、当前判断与下一主攻

继续使用 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`，不把新增等价范数接口当作动力学完成。

1. **保留精确 Gauss 单态与热尺度联合荷。** 使用并发 BDR 的联合秩障碍指导表示结构，避免把不可省略的单态维数误当作可删高能噪声。
2. **构造相位和重数正确的联合态。** 不能仅验收边界荷直方图；本轮实际中心相位反例已排除这种判据。配置 Gram 也必须保留取向信息或补齐其遗漏源。
3. **把相干修复送入实际跨界磁残差。** 薄条的对数范围给出一个已验证模型，但下一步要支付三维空间块的联合 beta/边界面积误差，而不是交换极限。
4. **以完整物理源的固定正物理时间损失验收。** 使用 PST20 的同一实际源律，接入 ETD40-PKR 的合法正残差，同时控制中性、所需电中心扇区和稀有慢源。手征子空间的正方差只是已有的定量样板。

本轮全部解析结论仍是 **PROVED-DRAFT**，附有范围明确的连续小图精确计算证书及同团队冷读。未完成外部独立模型/人工审计、Lean 内核验证、完整相互作用四维 Gibbs 抽样或增长格点区间谱。物理质量间隙、空间延伸及连续理论构造继续 **OPEN**。
