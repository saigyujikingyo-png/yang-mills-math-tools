> Frozen review completed before the later GitHub-write authorization. Read UPDATE-1821.md for subsequent developments and the packet README for publication status.

# Yang–Mills 动力学估计：截至 2026-12-03 17:55 UTC 的更新审阅与文献接入

## 结论

本轮最有价值的变化是：原 Wilson 作用已经给出更广的试词成本下界，有限盒中的新增空间信息也有更明确的统计信号；与此同时，线性旧词在慢态上的可见度障碍被进一步量化。因此下一步应同时推进两件事：构造改变条件均值的空间观测，以及控制新增观测与旧信息之间的真实交叉。只增加相同字母的负时间平移，已缺乏充分依据。

这里有三个必须分开的量：

1. 试词自身的 Gram 成本是否非退化；
2. 试词与同一真实传播源之间是否有相对响应；
3. 响应能否在去格距、扩盒及无界传播阶中保留同一个正数。

第一项已有新的原作用结果，第二项已有有限盒工作证据，第三项仍是质量间隙证明的核心开放输入。以下补充的 Schur 块判据、源加权副本交换界与滤子误差预算，都是帮助组织这一输入的工具，尚未生成目标各向同性连续 Wilson 族的共同正下界。

## 1. 核查范围与证据等级

本轮读取了上一轮 15:21 UTC 截止之后的十二个发行包概要，重点审阅其中八包的核心证明稿：`band-loss`、`past-loss`、`mirror-cone`、`mirror-aperture`、`angle-buffer`、`angular-residual`、`line-window`、`line-innovation`。另读取 `prefix-label`、`event-area`、`face-shift`、`seam-pair` 的概要与交接条件。

审阅采用固定提交，未将默认分支的旧时间误当成研究分支的最新状态。文献检索使用 GitHub、公开论文原文及 SciSpace；这是围绕当前缺口的针对性检索，不是全领域穷尽检索或新颖性认证。

独立运行了三组小模型/代数检查：Chebyshev 与 Schur 精确算例、无质量滤子校准、双副本四阶矩恒等式。没有重新生成本轮 Wilson 生产链，没有重放所有上游数据，也没有完成完整分析证明的 Lean 形式化。仓库报告的统计工作事件与本轮独立复算范围分别标明。

## 2. 最新两包改变了什么

### 2.1 `line-innovation`：全时空原面表成本与去首项后的新增信息

新稿对普通各向同性 SU(2)、四周期均为至少4的偶数、β≥2、每个无向面只计一次的任意平行基本面表给出

\[
\operatorname{Var}\!\left(\sum_i a_i\,\beta p_i\right)
\ge \frac9{5600}\sum_i|a_i|^2.
\]

这个下端针对原场线性组合，包含时间与横向位置一起变化；必须保留 βp 的归一，不能直接把常数搬给未乘 β 的面变量、重整化 Ward 源或传播后的余项。它比只控制一列或避开某些法向模式的成本更广，但并未证明相对物理损失有统一下端。

同包给出双墙几何的镜像成本控制。宽 M 个间距（M+1层）的零和带距两墙至少 d 时，镜像 Gram 被同侧 Gram 的 M/(4d+M) 倍控制。对 d=M，旧信息比例上端是1/5。若同源带内试词能解释总反射平方的2/5，即能保留新增份额

\[
\nu\ge\frac{(\sqrt8-\sqrt3)^2}{25}=0.048081641\ldots.
\]

这里的镜像估计允许单个x片内的横向非线性词，不能把跨x链接词直接纳入。源的总分母与零动量部分继续保留；零和限制只施加于试词系数。在原同源旋转、稠密覆盖和极限条件下，若所有需要的空间前缀共用ν，且位移ka∼s√T、k/N→0，则原稿的位移不等式给

\[
\Delta\ge-\log(1-\nu^2)/s^2.
\]

物理晚态的覆盖输入及共同前缀下端仍未支付。新六格盒实验不能直接当成这条无界族条件已经成立。

新 6³×132 数据包含 32 条外链、1792 帧。稿件在名义 95% 工作事件上报告：去掉时间零项后，PF₁、P²F₁ 两列任意组合的新增预测份额大于 1/1024，单项分别大于 1/2 和 1/16。工作事件仍依赖纯度、平衡及整链统计；交叉项有冷热差，未分层矩阵未通过，不能把该常数反复迭代到任意晚阶。

来源：[固定版 README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9607baf266b8569338e9e26ec3b64352336b520d/research/line-innovation-2026-12-03/math_tools/handoffs/2026-12-03/line-innovation/README.md)、[PAIRS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9607baf266b8569338e9e26ec3b64352336b520d/research/line-innovation-2026-12-03/math_tools/handoffs/2026-12-03/line-innovation/PAIRS.md)、[STRIP](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9607baf266b8569338e9e26ec3b64352336b520d/research/line-innovation-2026-12-03/math_tools/handoffs/2026-12-03/line-innovation/STRIP.md)。

### 2.2 `line-window`：同一有限盒的谱窗确实缩小

在原两盒各自普通纯度工作事件与完整立方轨道至少六重的条件下，指定面差 F 的循环空间转移谱顶分别低于 0.694448、0.579370。因而该源任意时间组合在 [3/4,1] 的真空谱权重为零。它包含x零频，F已消去y零与半周期模式；没有同样覆盖无差分零动量标量源。这是固定盒、指定源子空间的谱结论，不应缩写成全谱或连续理论的质量隙。

该包还有 PF、P²F 的新带预测回溯信号，以及五字符接触、带符号频率优化。后者把同口径充分宽度从数十亿缩到约 754 万、2241 万；改善很大，数值仍远超生产盒。谱窗依赖旧纯度工作事件，新增预测依赖旧档回溯工作模型，两者不可重复计入独立证据。

来源：[固定版 README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d62cb9e8257620424c17f69e983b246463f89c7e/research/line-window-2026-12-03/math_tools/handoffs/2026-12-03/line-window/README.md)、[ORBIT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d62cb9e8257620424c17f69e983b246463f89c7e/research/line-window-2026-12-03/math_tools/handoffs/2026-12-03/line-window/ORBIT.md)。

### 2.3 两包同时加强了线性试词的限制

`ESCAPE` 令中央态的相对一步损失为

\[
\delta_m=\frac{\langle m,(I-P)m\rangle}{\|m\|^2}.
\]

固定 β 下，对指定同面差的线性词库，即使覆盖整张 x,z 平面，若 y 两格步宽度 w 与过去层数 M 满足

\[
(w+1)^2(M+1)\delta_m\longrightarrow0,
\]

其可见份额仍趋零。它没有否定全部非线性带信息，也没有证明无质量；它说明特定线性词库在假想慢态上可能越来越失明。

来源：[ESCAPE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9607baf266b8569338e9e26ec3b64352336b520d/research/line-innovation-2026-12-03/math_tools/handoffs/2026-12-03/line-innovation/ESCAPE.md)、[TAIL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d62cb9e8257620424c17f69e983b246463f89c7e/research/line-window-2026-12-03/math_tools/handoffs/2026-12-03/line-window/TAIL.md)。

## 3. 为什么 Gram 下端仍不是动力学下端

令试词 Gram 为 G，与目标源的配对向量为 b。最优线性解释量为 b*G⁻¹b（有零方向时取合法商空间或伪逆）。G≥cI 首先给

\[
b^*G^{-1}b\le c^{-1}\|b\|^2.
\]

所以成本不退化可以帮助证明线性路线的能力上限；要给响应下端，还需 b 的同源控制与适当成本上端，或一个稳定重建定理。

以下正谱例把两件事严格分开。取转移谱

\[
\mu=\tfrac12\delta_{1/2}+\tfrac12\mathbf1_{(0,1)}(x)\,dx,
\qquad c_n=\tfrac12\left(2^{-n}+\frac1{n+1}\right).
\]

所有同侧 Toeplitz 表满足

\[
K_{ij}=c_{|i-j|}
=\tfrac12(1/2)^{|i-j|}
+\tfrac12\int_0^1x^{|i-j|}\,dx
\succeq\tfrac16 I.
\]

理由是 AR(1) 核 ρ^{|i−j|} 的 Fourier 密度最小值为 (1−ρ)/(1+ρ)，ρ=1/2 时是 1/3；积分项半正定。可是 μ 的支撑到达 1，源无隙。晚态的相对一步损失为

\[
1-\frac{c_{2n+1}}{c_{2n}}
=\frac{2^{-2n-1}+[(2n+1)(2n+2)]^{-1}}
{2^{-2n}+(2n+1)^{-1}}
\sim\frac1{2n+2}\to0.
\]

这个反例只说明“全尺寸同侧 Gram 下端”不蕴含“物理损失下端”；它没有满足 Wilson 的全部局域群积分与场方程条件。其作用是防止把新 PAIRS 估计放到证明链中的错误位置。

## 4. 17:26 之前的更新如何接上

### 4.1 线性过去的 99.8% 饱和

`past-loss` 的两把近端词，分别解释了同字母全部线性过去可解释量的至少 99.8644%、99.9675%。分母不是全部真实损失。全部线性过去相对于所选两时间方向真实损失的工作区间仍是 [0.03591,0.29067]、[0.07679,0.25953]，均未判定四分之一门槛。

同包对 d 个固定字母、过去 0,…,M 的线性表给结构限制：除去至多 d[k(⌈log₂M⌉+4)+2] 维后，解释量与真实损失之比至多 (1+M/h)(3−2√2)^(4k)。M=h=256、每字母64列、k=5 时，至少2d维方向的比例低于9.78×10⁻¹⁶。这个结论只限制该词库与该成本模型。

来源：[DATA](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3b8b9f49d2f6481657748983ecec27503a632dd6/research/past-loss-2026-12-03/math_tools/handoffs/2026-12-03/past-loss/DATA.md)、[BAND](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3b8b9f49d2f6481657748983ecec27503a632dd6/research/past-loss-2026-12-03/math_tools/handoffs/2026-12-03/past-loss/BAND.md)。

### 4.2 固定物理时间带的端点读谱

`band-loss` 令 R 为奇数、X_R=e^(−LH/R)、q_R=(1+c/R)⁻¹，给

\[
\Gamma_R=\tfrac12\langle1+T_R(2X_R/q_R-1)\rangle,
\qquad
\lim\frac{\log\max(1,\Gamma_R)}{\sqrt R}
=2\sqrt{(c-L\Delta_v)_+}.
\]

因此无界子列上 Γ_R≤exp(o(√R)) 是一个源隙充分输入。必须每个固定 R 先完成同相、同源、同归一的物理提取；有限热圆的反向跃迁会改变解释。前841项通过指841个奇数阶单行，不是841张完整矩阵。逐矩绝对误差的系数总量约按 (3+2√2)^R 增长；代数恒等式没有自动解决统计精度。

同包的 `MOMENTUM` 在 |sin(k/2)|≥σ₀>0 给体积和模式数一致的原 Wilson 下端。固定物理动量 p 在细化时 k=ap→0，因此此特定相对损失估计尚未覆盖目标低物理动量。后来 PAIRS 扩大了原场成本覆盖，并未自动补上这个相对损失缺口。

来源：[BAND](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6c9f5799c31f4c61459756747d343c04a7f36c21/research/band-loss-2026-12-03/math_tools/handoffs/2026-12-03/band-loss/BAND.md)、[MOMENTUM](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6c9f5799c31f4c61459756747d343c04a7f36c21/research/band-loss-2026-12-03/math_tools/handoffs/2026-12-03/band-loss/MOMENTUM.md)。

### 4.3 三朝向路线把误差写成完整平方

`angular-residual` 给出

\[
B_X-C=D_0-\Re\langle m_-,U_Rm_+\rangle-\|h-ZX\|^2.
\]

最后一项分成边界条件均值逼近误差与臂内噪声。增加独立条件臂只降低后者。固定空间跨度的词在指定晚时几何中有障碍；有希望的观测支持须随 √T 尺度扩大，并支付相同归一下的交叉。

对于不同母词，`mirror-cone` / `mirror-aperture` 提议共同正权半正定时间表 W，验收 tr(WV)−ηtr(WD)。它避免对每个带符号时间方向都要求同样份额，但仍须遵守原旋转读谱定理的低窗、稠密性与相匹配条件。它与完整矩阵 Loewner 收缩是两条不同充分路线。

来源：[ANGLE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d6eeba31d97b184bd2b1e74f45d686400f8f6df2/research/angular-residual-2026-12-03/math_tools/handoffs/2026-12-03/angular-residual/ANGLE.md)、[ROTATION](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a987138da70c029ed7db8e8005ee47fc1e9b5f25/research/mirror-cone-2026-12-03/math_tools/handoffs/2026-12-03/mirror-cone/ROTATION.md)。

## 5. 补充工具一：允许近邻交叉持续存在的块判据

这是标准加权 Schur 测试在项目真实损失上的应用，不主张是新基础定理。

固定同一物理 h、同一真空与去真空源空间。按真实 Gram 将新增方向正交分块 V_i，令

\[
\mathcal D=I-e^{-hH},\qquad E_i=\mathcal D_{ii}\succeq bI,
\quad C_{ij}=E_i^{-1/2}\mathcal D_{ij}E_j^{-1/2}\;(i\ne j).
\]

若所有有限前缀共同满足

\[
\sup_i\sum_{j\ne i}\|C_{ij}\|\frac{w_j}{w_i}\le\rho<1
\]

且 w_i>0，则

\[
\boxed{\mathcal D\succeq(1-\rho)bI.}
\]

证明：置 z_i=E_i^(1/2)u_i，以加权2ab不等式控制交叉二次型，得其绝对值≤ρΣ‖z_i‖²，再由 E_i≥bI 即得。对全部有限支撑向量一致的界延续到闭包。若该闭包为相关循环空间或全部非真空物理空间，才得到对应谱隙；任意有限选词空间不够。

这一判据允许每层都有不消失的近邻交叉。例如对角1/2、邻项−1/8的 Jacobi 损失矩阵，归一交叉行和是1/2，统一下端是1/4；其逐次总交叉平方并不可和。邻项改成−1/4时行和变1，只给0，正确识别临界模型。

### 有限核心与预先证明的无限尾

若尾部 T≥γI，把整体写为 [[A,R],[R*,T]]。设 η<γ、A−ηI>0，且原动力学给出 τ_N≥Σ_(j>N)‖R_j‖²。只需核验有限矩阵

\[
\sum_{j\le N}R_jR_j^*+\tau_NI
\preceq(\gamma-\eta)(A-\eta I)
\]

便由 Schur 补得到整体下端η。有限证书的作用是验收已经证明的尾预算；不能从前N项小推定余尾小。

对应缺口：真实新块损失 b、近邻交叉算子下端、远块尾 τ_N。白化后的时间基不一定保留局域几何。Lanczos 可以三对角化固定步长的 Krylov 表，但其观察时间随表长增长，不能免费兼得固定物理时间带。

与仓库关系：[EXTEND](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3b8b9f49d2f6481657748983ecec27503a632dd6/research/past-loss-2026-12-03/math_tools/handoffs/2026-12-03/past-loss/EXTEND.md) 的平方可和条件与此互补；二者均没有提供尚缺的原 Wilson 常数。

## 6. 补充工具二：源加权副本连接与相对条件方差

本轮读到的最值得实际移植的动力学机制，是 Shen 的各向异性规范场副本交换。其已证参数域容许两个取向任意有限耦合，其他取向足够小；通过非负标记、层积分与未连接时的副本交换控制协方差。下述推导是对这一机制的条件性接入，尚未在目标各向同性 Wilson 源上完成。

取两个独立完整副本 X,X′，允许再增添标记，边缘保持 μ⊗μ。设对给定边界 σ-代数 B 的每个可测 G，都存在同一个事件 A 使

\[
\operatorname{Cov}(F,G)
=\frac12\mathbb E[(F-F')(G-G')\mathbf1_A].
\]

定义源加权连接份额

\[
\alpha_F=\frac{\mathbb E[(F-F')^2\mathbf1_A]}{2\operatorname{Var}F}.
\]

Cauchy–Schwarz 和条件期望的变分表征直接给出

\[
\boxed{\mathbb E\operatorname{Var}(F\mid B)
\ge(1-\alpha_F)\operatorname{Var}F.}
\]

这个形式与同源相对桥方差的目标接近，但代入前须识别同一源、测度、边界 σ-代数和归一。只为某一对 F,G 证明交换恒等式，不足以控制全部边界预测。把裸面换成传播余项后，支持与交换行为也须重新证明。

与最新空间新增信息路线衔接时还有一项独立成本。设旧信息为A、新带为B，Q是到A∨B的条件投影，m是中心波。若交换界给 ||P_A m||²≤α_m||m||²，则精确正交分解给

\[
\frac{\|(Q-P_A)m\|^2}{\|m\|^2}
\ge1-\alpha_m-\varepsilon_{\mathrm{loc}},
\qquad
\varepsilon_{\mathrm{loc}}
=\frac{\|m-Qm\|^2}{\|m\|^2}.
\]

因此，“旧边界不能预测”与“新增带确实覆盖剩余信息”须分别控制。前者可尝试副本交换，后者需要局部化或稳定重建。传播波一般不是A∨B可测，不能擅自令ε_loc=0。

### 四阶矩给出一个可支付的预算

对实中心源，令 κ_F=EF⁴/(Var F)²。独立副本满足

\[
\mathbb E(F-F')^4=2\mathbb EF^4+6(\operatorname{Var}F)^2.
\]

从而

\[
\boxed{\alpha_F\le
\sqrt{\frac{\kappa_F+3}{2}}\sqrt{\mathbb P(A)}.}
\]

若要保留条件方差比例η，只需右端≤1−η。这里的四阶矩必须属于同一个真实目标源；裸面四阶矩不能替代晚态余项的归一四阶矩。正权源合计只要求按各源方差加权后的总成本过线，可与共同正权时间表相接。

这也解释为什么“坏连接概率很小”仍可能不够。取 F 为 Bernoulli(ε)、A={F≠F′}，则 P(A)=2ε(1−ε)→0，但α_F=1，且四阶矩界恰好取等。稀有连接可以承担源的全部方差。

建议先在文献已控制的各向异性区实现上述同源接口；若成功，再研究粗化后的有效标记活动度与生成多环项。不能把小耦合标记常数直接代入生产 β，且须对齐不同论文的 Wilson β 约定。

## 7. 补充工具三：源加权滤子误差预算

`mirror-aperture/DIFFERENCES` 已指出：时间差分阶数 d=o(√T) 与 d/√T→c>0 会产生不同空间读谱极限。临界差分可使无质量自由模型出现非平凡空间衰减；必须校准滤子。

在原旋转微分恒等式成立的条件下，设

\[
w_T(E)=\sum_l a_l e^{-\delta_lE}\ge0,
\qquad D_w=\int w_T(E)e^{-(T-2b)E}\,d\mu_q.
\]

可以把点态对数导数界，替换为直接的同源加权额外项预算

\[
\Xi_T=
\frac{\int E|w_T'(E)|e^{-(T-2b)E}\,d\mu_q}
{\sqrt T D_w}\to0.
\]

因为旋转微分式的滤子额外项被 |p|≤E 上控为 Ξ_T。这个替换必须另保留滤后能量向同一谱底集中的条件 ε_T=E_(w,q)|E−Δ|→0，以及原旋转误差趋零。不能只凭绝对系数放大 Γ_T 次指数，就推断滤后仍集中到原谱底。

对 |s|≤S，得到

\[
|\chi_T'(s)+s\Delta\chi_T(s)|
\le S\varepsilon_T+\Xi_T+\text{原旋转误差}.
\]

还可用有限时距配对上控 Ξ_T：

\[
\Xi_T\le
\frac{\sum_l|a_l|\delta_l
[D_q(T+\delta_l-\epsilon)-D_q(T+\delta_l)]}
{\epsilon\sqrt T D_w},
\]

其中所有时距保留正缓冲。小模型表明，高能处有零点、点态对数导数无界的滤子仍可满足此加权预算；该补充只校准读谱，不制造正响应。

来源：[DIFFERENCES](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ee94e2c6236ca501992ebb74d415c7a8d84bff7f/research/mirror-aperture-2026-12-03/math_tools/handoffs/2026-12-03/mirror-aperture/DIFFERENCES.md)。

## 8. 文献筛选及具体接入点

以下均查看原文相应论证，详细假设见随包 `literature/targeted_dynamics_sources.md`。

|原始文献|接入项目的具体部位|仍需证明的 Wilson 输入|
|---|---|---|
|[Menz, A Brascamp–Lieb type covariance estimate, 2014](https://arxiv.org/pdf/1402.5160)|以条件 Poincaré 常数和混合 Hessian 组成完整比较矩阵；借鉴方向估计与加权逆矩阵组织交叉|群几何版本、源适配的条件常数、交叉界；辅助 Poisson 算子不等于物理 H|
|[Grunewald–Otto–Villani–Westdickenberg, Two-scale approach, 2009](https://www.numdam.org/article/AIHPB_2009__45_2_302_0.pdf)|把条件内部、粗变量边缘与混合项分别记账|粗变量自身的统一不等式；内部混合快不支付外层记忆|
|[Piazza–Shen, 2D SU(N) at all couplings, 2026](https://arxiv.org/pdf/2610.35286)|二维精确块积分变为群卷积，再控制粗作用导数；这是实际产生粗层控制的机制|四维积分生成的完整多环作用及导数范数；固定 β 常数不能直接去截止|
|[Shen, Anisotropic lattice Yang–Mills, 2026](https://arxiv.org/pdf/2611.39042)|双副本交换把关联限制到连接事件；可尝试接同源加权连接份额|共同边界交换、同源四阶矩或直接加权估计、各向同性物理尺度闭合|
|[Xu, Space decomposition and subspace correction, 1992](https://numerik.mi.fu-berlin.de/wiki/SS_2020/NumericsIII_Dokumente/Xu92.pdf)|把扩充词表改写为稳定分解与交叉控制|真正构造稳定重建，常数在源阶、体积、格距上一致|

三篇较早论文提供组织与闭合定理；两篇近期规范场论文提供已在特定参数域实现的机制。不能把已知闭合定理的未知假设重新命名后，当作新动力学。

特别值得借鉴的二维机制：精确积分一个有结构的内部区域后，控制实际生成的全部粗作用，随后闭合条件层与边缘层。四维若只保留一个有效 plaquette 耦合，而未控制其余生成项对同源响应的反馈，就没有完成这个步骤。

## 9. 建议下一轮的三项具体任务

### A. 优先：空间零和非线性带词的同源新增响应

固定源、总反射分母、物理缓冲与两墙几何。空间范围按原读谱尺度扩大，使用双墙零和条件获得镜像成本预算。词候选可包括规范不变环的乘积、按局部幅值分箱后的环、条件期望的低阶近似；每项都须先减去旧信息的预测部分。

验收同时记录：总响应、旧预测成本、新旧交叉、边界均值逼近误差、臂内抽样噪声。增加条件臂之前先判断哪个误差占主导。有限盒两列过线是值得保留的阳性证据，但自由整体后移后的同一份额必须另测另证。

### B. 理论优先：按源加权的副本连接

在 Shen 的已知参数域，选一个与项目几何一致的源/边界对，证明对整个边界观测类成立的交换消去，再控制 α_F。优先争取直接加权控制；四阶矩乘小概率是较易分工的充分方案。目标是拿到可检查的原作用输入，而不是再新增一个未知收缩常数。

### C. 扩表闭合：近邻块与远尾分开

在真实 Gram 正交化之后，对同一损失算子测或估新块下端、近邻交叉与远尾。有限数据可选择分块方案；正式证书需要预先证明的尾界。正权旋转路线与完整矩阵路线分别验收，不能用一项正合计替代全方向 Loewner 下端。

|推进路线|近期可判定输出|真正的通过标准|
|---|---|---|
|非线性新带|自由后移后仍有新增响应，且与臂内噪声区分|原物理尺度与无界子列上的共同相对余量|
|副本交换|共同事件、交换恒等式、同源四阶矩/加权连接|α_F统一小于1，且准确接到原物理桥方差|
|块比较矩阵|有限核心、近邻带、远尾预算|所有前缀共同下端，覆盖相关循环空间或稠密物理源表|

## 10. 当前判断与剩余大缺口

项目对观测设计的认识有实质进展。已经能说明哪些线性扩表会失效、哪些空间范围必须增加、怎样保持真实同侧成本，以及为什么源加权而非普通概率才控制相对方差。这些结论可以指导研究资源分配，即使最终证明采用另一条路线也有价值。

对严格质量间隙的判断仍需克制。尚缺：目标各向同性原 Wilson 家族中的同源晚态响应；扩盒、去格距和无界时间/表阶的统一常数；热圆与指定真空的可控传递；重整化源、低谱覆盖和全物理谱的稠密性/通道匹配。固定盒谱窗、统计正号、局部成本下界、代数归约分别支付不同环节。

更值得乐观的是，下一步已经可以围绕具体的原作用对象开展：非线性带条件均值、源加权连接、损失交叉矩阵及生成多环作用。仍不适合给出“距离完成还有多少百分比”或攻克成功概率；当前没有支撑这种数值判断的校准依据。

## 11. 随包材料与独立验证

- `band/REVIEW.md`：band-loss / past-loss 审阅、块 Schur 证明与有限核心证书。
- `geometry/REVIEW.md`：四包几何审阅、带明确谱集中假设的滤子预算。
- `line_window/REVIEW.md`、`line_innovation/REVIEW.md`：17:48/17:55 两包追加审阅。
- `literature/targeted_dynamics_sources.md`：五篇原始论文的假设、机制与接入缺口。
- 三个 Python 检查脚本及输出：精确小模型，不是 Wilson 原场动力学证明。
- 固定来源副本、发行提交清单与 SHA256 文件清单。

代码检查均可在解包根目录重新运行。所需依赖：Python 3 与 SymPy；其余两组使用标准库。未新增 Wilson 生产链，未提交远端代码，未唤醒项目主控。
