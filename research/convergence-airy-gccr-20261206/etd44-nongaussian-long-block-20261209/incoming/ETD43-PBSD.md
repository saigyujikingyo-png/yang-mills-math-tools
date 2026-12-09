# ETD43｜真实正半步桥、完整有符号源与联合准备代价

2026-12-09。接续共享研究分支的 **09b43449（ETD42）**。本轮没有从 ETD27 重复推导；先完整接入 ETD40-PKR、BDR、CBDV、ETD41-BCV 和 ETD42 的相关成果，再攻克它们留下的实际输入。

**本轮新增的关键接口是：原始连续 SU(2) Wilson 动能的所有正分数次幂都有真正的正积分核。因此 \(K^{1/2}M^2K^{1/2}\) 可以接入同一个真实 Perron 归一化下的正桥测度。** 同时，实际全填充平面图给出一个更强的反向结论：即使整个空间区域的相对 Gram 框架在源权下几乎处处非退化，完整有符号物理源仍然可以很慢。有限阶冷真空的误差累积，以及含共享磁链接的绕行谱窗口，也获得了定量结果。

所有新解析结论保持 **PROVED-DRAFT**。本轮完成 **7 个真实的障碍—原始证明—回攻过程，保留 7 个新增返回；20 个配额仍缺 13 个**。四份核心程序已由根端按原字节复制到新目录重放，全部退出零、stderr 为空、结果逐字节一致。同模型审读不等于外部独立审计。目标四维非微扰动力学、空间延伸、连续理论与完整物理谱匹配仍 **OPEN**。

[完整证明包](etd43-signed-boundary-preparation-20261209/README.md) · [事件账本](etd43-signed-boundary-preparation-20261209/EVENT-LEDGER.json) · [原始文献与读取范围](etd43-signed-boundary-preparation-20261209/SOURCES.md) · [冻结重放](etd43-signed-boundary-preparation-20261209/REPLAY.json) · [尚缺输入](etd43-signed-boundary-preparation-20261209/OPEN-INPUTS.md)

## 一、PK43-1：真正的 Wilson 半步核是正的

此前的相干准备使用
\[
A=MKM,\qquad G=K^{1/2}M^2K^{1/2}.
\]
两者同谱，但 Hilbert 空间中的正半定性本身不能保证 \(K^{1/2}\) 有非负坐标核。ETD40-CBDV、ETD42 对这一点作了正确保留；若直接把 \(G\) 当成正概率桥，尚缺一个输入。

这次从该障碍触发检索，实际读取了 Hartman 1976 的无限可分定理、Green 函数证明、卷积分割与无穷小阵列论证，以及正式勘误。经典结论是
\[
F_\beta(s)=\frac{I_{\sqrt{s}}(\beta)}{I_0(\beta)}
\]
为非负随机变量的无限可分 Laplace 变换。无限可分性来自原始定理；本轮不宣称发现这个特殊函数结论。

取指数倾斜
\[
L_\beta(s)=\frac{F_\beta(1+s)}{F_\beta(1)}
=\frac{I_{\sqrt{1+s}}(\beta)}{I_1(\beta)}.
\]
对每个 \(t>0\)，存在概率测度 \(\nu_{\beta,t}\)，满足
\[
\int_0^\infty e^{-su}\nu_{\beta,t}(du)=L_\beta(s)^t.
\]
在单位 \(S^3\simeq SU(2)\) 上使用
\[
\mathcal C=-\Delta_{S^3},\qquad \mathcal C_n=n(n+2).
\]
由于 \(\sqrt{1+n(n+2)}=n+1\)，原始 Wilson 系数
\(c_n=I_{n+1}(\beta)/I_1(\beta)\) 恰好给出
\[
\boxed{
K_\beta^t=\int_0^\infty e^{-u\mathcal C}\,\nu_{\beta,t}(du),
\qquad \beta>0,\ t>0.}
\tag{1}
\]

这是**原始 Wilson 核的精确表达**。随机时间并没有被固定为 \(1/(2\beta)\)。完整 Bessel 表示尾保证所得核光滑；随机时间在零点没有原子，正热时间的紧群热核严格为正，因此每个 \(K_\beta^t\) 都有严格正、Haar 归一的核。

逐条原始链接使用独立的辅助时钟先验，再执行完整 Gauss 积分与全部磁作用，就得到完整空间切片上的正核。这里的独立性只属于辅助动能先验；在磁作用和端点权重重加权以后，不宣称时钟或面元独立。

还必须区分：
\[
-\log K=\sum_e\phi_\beta(\mathcal C_e),
\qquad \phi_\beta=-\log L_\beta,
\]
与错误的全切片单时钟 \(\phi_\beta(\sum_e\mathcal C_e)\)。二者在完整物理四边形上已经有不同的特征值。也不能由 (1) 推出
\((MKM)^t=M^tK^tM^t\)；磁作用与动能并不对易。

[完整证明、源文勘误和归一化检查](etd43-signed-boundary-preparation-20261209/root/PK43-1-POSITIVE-FRACTIONAL-WILSON-BRIDGE.md)。

## 二、把半步正性送回真正的有符号源损失

令 \(V=K^{1/2}M\)，于是 \(A=V^*V\)、\(G=VV^*\)。取它们真实归一化 Perron 向量 \(\Omega_A,\Omega_G>0\) 和共同根 \(\lambda_0\)。本轮的正性输入允许定义真正的联合概率：
\[
\boxed{
d\Pi(x,y)=
\lambda_0^{-1/2}\Omega_A(x)V(y,x)\Omega_G(y)\,dx\,dy.}
\tag{2}
\]
两个边际分别恰为 \(\Omega_A^2dx\) 和 \(\Omega_G^2dy\)。

以 \(\mathsf C f=\mathbb E_\Pi[f(X)\mid Y]\) 表示真实条件期望，以 \(P_A,P_G\) 表示两种坐标中使用真实 Perron 根的 Doob 传递，则
\[
\boxed{\mathsf C^*\mathsf C=P_A,\qquad
\mathsf C\mathsf C^*=P_G.}
\tag{3}
\]
因此对任意完整物理复源，
\[
\boxed{
\mathbb E_\Pi\operatorname{Var}(f(X)\mid Y)
=\langle f,(I-P_A)f\rangle.}
\tag{4}
\]
完整 Gauss 条件、源之间的干涉、中性非真空源以及原模型的七个电中心通道都保留。非平凡中心投影自身的核仍可能带符号；不能将原始正核误写成各电扇区分别都有正坐标核。

这组条件方差恒等式属于标准算子机制。本轮支付的是它在**真实分数次 Wilson 核**上的正性假设。它让原来仅有谱等价的 \(A/G\) 接口拥有了正共同测度，却没有产生方差的一致正下界，也没有给出未知 Perron 律的有效抽样器。

任意整数 \(N\) 可以由交替条件核构造 \(\mathsf C_N\)，使
\(\mathsf C_N^*\mathsf C_N=P_A^N\)，从而精确表示
\(\langle f,(I-P_A^N)f\rangle\)。这里有 \(N\) 次辅助半步条件化；其范数平方对应原来的 \(N\) 步谱量，不能把辅助路径直接叫作 \(N\) 个原始时间步。

## 三、SL2/SL3：整个空间的好 Gram 框架仍不保证快动力学

这一反向检验采用 **全部原始面元均填充的 \(L\times L\) 平面 Wilson 图**，保留全部链接、磁面、Gauss 和实际 Perron 归一化。它不是删掉目标三维空间格跨面之后得到的比较模型；结论严格限于所述实际图族。

在每个固定 \(L\) 的完整冷极限中，真实传递算子的第一中性非真空模式来自最低颜色三重态的径向二阶激发：
\[
f_L=\frac{|Z|^2-3}{\sqrt6},\qquad
P_Lf_L=e^{-2\omega_L}f_L,
\]
\[
\omega_L=
2\operatorname{arsinh}\!\left(
\frac{\sqrt8\sin(\pi/[2(L+1)])}{2}
\right).
\]
它是 Gauss 单态；线性颜色振子没有被冒充成物理源。完整固定图算子收敛给出对应的真实有限 \(\beta\) 本征分支 \(f_{\beta,L}\)。

令 \(F_{\beta,L}=J_2f_{\beta,L}\) 是规范化双副本差源，\(\mathcal L_N,\mathcal E_N\) 是已有实际完整桥的幅度损失与条件方差。则
\[
\boxed{
\lim_{\beta\to\infty}
(\mathcal L_N+\mathcal E_N)(F_{\beta,L})
=1-e^{-4N\omega_L}
\le\frac{4\sqrt2\pi N}{L+1}.}
\tag{5}
\]

### 四个真实锚点的结果

选四个互不相邻的原始面元，以原始树运输到同一根。允许在观察两份完整构型以后再选择 \(O\in SO(3)\)、\(n\in S^2\)，定义实际相对框架。证明得到：对任意 \(\varepsilon>0\)，存在与 \(L\) 无关的热尺度阈值 \(\delta_\varepsilon>0\)，使
\[
\inf_{L\ge3}\lim_{\beta\to\infty}
\int_{\{\beta\Gamma_{\beta,L}>\delta_\varepsilon\}}
|F_{\beta,L}|^2\,d\pi_{\beta,L}^{\otimes2}\ge1-\varepsilon.
\tag{6}
\]
核心是完整相关冷协方差
\[
\Sigma_L=\sqrt{C_L(C_L+4I)^{-1}}
\]
在所选面元上的压缩满足
\((\Sigma_L)_{SS}\succeq I_4/\sqrt6\)。全局最低频率变软时，这个局部框架没有随之退化。完整对齐网与相关小球体积给出统一下尾；源与框架的相关性由真实四阶矩
\(\mathbb E|J_2f_L|^4=5\) 支付，没有独立性假设。

[SL2 完整证明](etd43-signed-boundary-preparation-20261209/signed_loss/SL2-GOOD-RELATIVE-FRAME-SOFT-SOURCE.md)。

### 把所有 \(L^2\) 个原始面元加入，反例仍然存在

四锚点结果不能自动回答“加入完整区域是否修复”的问题，因为四锚点贡献在全场平均中会被 \(L^2\) 稀释。SL3 因此另行记录障碍、读取原始二次型证明并回攻。

定义
\[
\Gamma_{\beta,L}^{\rm all}
=\frac1{L^2}\min_{O,n}\sum_p
\left|
\operatorname{Ad}U_p\,O\operatorname{Ad}V_p^{-1}O^Tn-n
\right|^2.
\]
这里的和覆盖全部原始面元，包括软模的整个支撑。获得固定热阈值下的源加权估计：
\[
\boxed{
\limsup_{\beta\to\infty}
\int_{\{\beta\Gamma_{\beta,L}^{\rm all}\le8/\sqrt6\}}
|F_{\beta,L}|^2\,d\pi_{\beta,L}^{\otimes2}
\le
\min\!\left\{1,\frac{\sqrt{5040}}L,
6\sqrt{10}\,e^{-L^2/8192}\right\}.}
\tag{7}
\]

证明保留所有空间相关性。用完整场的 \(3\times3\) 矩阵
\(S_X=X^TX/L^2\)、\(S_Y=Y^TY/L^2\)、\(H=X^TY/L^2\)
同时控制全部 \(O,n\)；其真实相关预算是
\(\operatorname{Tr}\Sigma_L^2\)，而非独立面元数。

(5) 与 (7) 说明，取 \(N_L=o(L)\)，好框架的源权趋于一，同一个真实物理源的完整 signed loss 却趋于零。源权的有限 \(\beta\) 准入通过真实 Haar 本征波函数的 \(L^2\) 收敛完成，避免除以小真空波函数。可以逐 \(L\) 选出有限的实际 \(\beta_L\) 并支付增长 \(N_L\) 的本征值误差。

**此处仍是先固定 \(L\) 取冷极限，再扩大 \(L\)，或相应的实际有限 \(\beta_L\) 对角序列。没有证明 \(\beta_L\asymp\log L\)。** 因而它排除的是上述 Gram 占有率单独推出动力学储备的推理；它不否定目标四维质量间隙，也不排除带有时间作用、集体输运和源相位代价的 Gram 方法。

[SL3 完整证明](etd43-signed-boundary-preparation-20261209/signed_loss/SL3-ALL-FACE-FRAME-CONCENTRATION.md)。

## 四、BP43-1：有限阶冷真空修正的联合极限成本

这一方向解决的是不同问题：一个局部真空试探在固定图上越来越准确，是否足以在 \(\beta\) 只按体积对数增长时保持真实 Rayleigh 分母？

对原始四链接填充方形的完整特征标空间，ETD41 的热核试探为
\[
v_\beta^{[0]}\propto
\sum_{n\ge0}(n+1)e^{-\sqrt2 n(n+2)/\beta}\chi_n.
\]
令 \(F_\beta^{[0]}\) 为其真实真空重叠平方，
\(R_\beta^{[0]}=\langle v,G_\beta v\rangle/\lambda_0(G_\beta)\)。
本轮从完整整数 Fourier 积分建立加权的全表示余项，并在同一个实际特征标网格上做谱残差展开，得到
\[
1-F_\beta^{[0]}
=C_0\beta^{-2}+O(\beta^{-3}),\qquad
1-R_\beta^{[0]}
=D_0\beta^{-2}+O(\beta^{-3}),
\]
\[
C_0=\frac{3571}{65536}+\frac{15\sqrt2}{2048}
=0.0648471452322\ldots,\qquad
D_0=0.0629738264404\ldots.
\tag{8}
\]

用 \(M\) 个填充单元及 \(M-1\) 条原始桥边构成连通 cactus，完整保留相关桥旋转、共同 Gauss 和所有相对角向通道。这个实际图的精确结构允许将局部误差累积写成：
\[
\boxed{
-\log F_{M,\beta}^{[k]}
=\frac{C_kM}{\beta^{2k+2}}\bigl(1+O_k(\beta^{-1})\bigr),\quad
-\log R_{M,\beta}^{[k]}
=\frac{D_kM}{\beta^{2k+2}}\bigl(1+O_k(\beta^{-1})\bigr),
\quad C_k,D_k>0.}
\tag{9}
\]
对每个固定修正阶 \(k\)，余项常数与 \(M\) 及桥树形状无关。这次支付的是任意 \(M=M(\beta)\) 的**同时极限**。

所以在 \(\beta=\kappa\log M\) 上，任意固定阶都仍有 \(R_{M,\beta}^{[k]}\to0\)，完整真空消元证书失败。与此同时，继承的完整 rooted 单元谱及真实桥收缩给出：对全部足够大的 \(\beta\)、所有 \(M\)，真实非真空比 \(q_{M,\beta}\le1/4\)。因此，这是**实际有隙图族上的试探准备失败**。

### 显式修复已经写出，但它的增长范围有限

取 \(x=(n+1)/\sqrt\beta\)，第一修正多项式为
\[
h_1(x)=\frac{7\sqrt2}{96}x^4
-\left(\frac{3\sqrt2}{8}+\frac{15}{64}\right)x^2
+\frac{55\sqrt2}{1024}+\frac9{32}.
\]
将每个热核系数乘以 \(1+h_1(x)/\beta\)，完整连续群试探的首个损失改为
\[
1-F_\beta^{[1]}=C_1\beta^{-4}+O(\beta^{-5}),\qquad
1-R_\beta^{[1]}=D_1\beta^{-4}+O(\beta^{-5}),
\]
其中 \(C_1=0.0299107400520\ldots\)、\(D_1=0.0293735644785\ldots\)。

可支付的同时增长范围由 \(M=o(\beta^2)\) 提高到 \(M=o(\beta^4)\)。一般固定阶的最高系数
\[
[x^{4j}]h_j=\frac1{j!}\left(\frac{7\sqrt2}{96}\right)^j>0
\]
保证总有非零的下一阶误差。这里未控制随 \(j\) 增长的余项，不能代入 \(j\sim\log M\)。

真实正谱还给出所有 \(N\ge1\) 的
\(F\le R_N\le F+4^{-N}(1-F)\)。所以在这个实际控制图族上，固定物理时间 \(N\asymp a^{-1}\) 并不自动拯救固定阶试探；真实传播的收缩可以很好，试探分母仍然崩溃。已有 BDR 的实际对数深度过滤修复被保留为继承结果，计零新增。

[完整同时极限证明和代数递归](etd43-signed-boundary-preparation-20261209/boundary_prepare/REPORT.md)。

![原始平面模型有序冷极限中的全场框架与源损失；真实 cactus 试探的误差累积](etd43-signed-boundary-preparation-20261209/figures/signed-loss-and-preparation.svg)

左图来自 (5)、(7) 的解析公式，明确只画有序冷极限；右图使用冻结的 \(\beta=16\) 连续特征标计算及真实 cactus 乘积恒等式，是浮点诊断。两图均不表示目标四维 Gibbs 实验或四维谱区间证书。

## 五、PC1/PC2：共享磁链接的绕行谱不能被局部磁证书遗漏

采用三个原始路径长度为 \(3,3,1\) 的七链接 complex，其中一个四边形填充原始磁面，另一个循环是该图的孔。它具有真实共享链接，动能并不分解成独立磁面与旁观转子。完整物理空间为
\[
L^2(SU(2)^2)^{\text{共同共轭不变}}.
\]

设 \(H_m\) 是第二循环的完整 doubled-spin \(m\) 空间。实际单位表示纤维的范数支配给出，对所有 \(\beta>0,m\ge0\)，
\[
\Omega(U,V)=\phi(U),\qquad
\lambda_0(A)=\lambda_0(MK_U^4M),\qquad
\boxed{\|A|_{H_m}\|\le c_m^3\lambda_0.}
\tag{10}
\]
完整角向与重数空间未截断。

用基本角色作中心奇源，并仅对显式原始一链接概率律微分，得到
\[
\boxed{c_1^4<q_{\rm odd}\le c_1^3,\qquad c_1=I_2(\beta)/I_1(\beta).}
\tag{11}
\]
严格下界中的额外正项来自实际共享磁链接。它不是独立转子近似。因而该中心奇分支的单步谱损失为 \(\Theta(\beta^{-1})\)，并有
\[
\frac92\le\liminf_{\beta\to\infty}\beta(1-q_{\rm odd})
\le\limsup_{\beta\to\infty}\beta(1-q_{\rm odd})\le6.
\]
尚未证明唯一首阶系数存在。

只有一个奇源仍不足以判断完整谱窗口。PC2 放弃了未证明的高阶角色正协方差假设，转用全群恒成立的角色路径代价：
\[
0\le1-\frac{\chi_m(g)}{m+1}
\le\frac{m(m+2)}3(1-\operatorname{Re}g).
\]
在同一个实际 Perron 增量律下积分，得到每个 \(H_m\) 的真实特征值：
\[
\boxed{
\left[1-\frac{m(m+2)}3(1-c_1)\right]_+^4
\le\frac{\lambda_m}{\lambda_0}\le c_m^3.}
\tag{12}
\]

对 \(L_N=(A/\lambda_0)^N\) 和固定 \(0<\rho<1\)，定义
\[
R=\left\lfloor
\sqrt{1+\frac{3(1-\rho)}{4N(1-c_1)}}-1
\right\rfloor.
\]
其真实谱窗 \(\mathbf1_{[\rho,1]}(L_N)\) 至少有 \(R+1\) 个正交物理方向；其中奇方向至少 \(\lceil R/2\rceil\)，中性非真空方向至少 \(\lfloor R/2\rfloor\)。沿 \(N=o(\beta)\)，
\[
R\sim\sqrt{\frac{(1-\rho)\beta}{2N}}.
\]
因此，任何 \(0\preceq F\preceq L_N\) 若要支付严格残差
\(\|L_N-F\|<\rho\)，必须保留至少 \(R+1\) 个方向。这是实际完整谱的必要秩费用，不是一个 Gram 条件数估计。

该图只有其自身的一个绕行中心通道；没有目标三维 torus 的完整几何。在 \(\beta\asymp\log(1/a)\)、\(N\asymp a^{-1}\) 时，\(N=o(\beta)\) 不成立，不能将这个有限图慢分支写成目标四维反例。

[PC1 完整证明](etd43-signed-boundary-preparation-20261209/physical_certificate/REPORT.md) · [PC2 完整窗口与秩证明](etd43-signed-boundary-preparation-20261209/physical_certificate/PC2-COMPLETE-WINDING-WINDOW.md)。

## 六、SL1：一个正向结果覆盖完整实际源窗

除了反向检验，本轮还把 BCV 的指定手征源族扩展到填充 cactus 的**完整真实中心化物理谱窗**。

若根 Doob 非真空范数为 \(q_\beta\)，并令
\(d=\max\{j\le M:q_\beta^j\ge\theta\}\)，完整源投影的对角满足
\[
K_{\theta,M}(u)\le
\theta^{-2}\sum_{j=1}^{d}\binom Mj(e^{4\beta}-1)^j.
\]
全局阈值只支付一次 \(\theta^{-2}\)。所有径向、角向、Gauss 配对与相干组合都由这个投影界同时覆盖。

接入同一实际两副本桥后，对整个窗口中的 \(f\)，
\[
\boxed{
\mathcal E_N(J_2f)\ge
\left[
1-Q_\beta^{2N}
-2\theta^{-2}\sum_{j=1}^{d}\binom Mj(e^{4\beta}-1)^j
t_{\beta,N}^{M}
\right]\|f\|^2.}
\tag{13}
\]
\(Q_\beta\) 是此前已经证明的 cactus 全物理范数界，\(t_{\beta,N}\) 是同一真实匹配亲和度。括号若为负，只使用方差的非负性。

这是完整源窗的真实方差结果，但它使用已有 cactus 收缩，不能称为新的独立谱隙证明。固定 \(N,\theta\) 的费用可以支付；当 \(N\asymp a^{-1}\) 时，已有亲和度价格仍不适用。原始目标跨面作用也没有由 cactus 分解支付。

[SL1 完整证明](etd43-signed-boundary-preparation-20261209/signed_loss/SL1-COMPLETE-WINDOW-VARIANCE.md)。

### 并发接入：真实局部条件方差已经有了新的价格

发布前新到的 [ETD43 条件方差与集体障碍稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/66aee05806622036bd6eec2b56ee8e5b82d9145d/research/convergence-airy-gccr-20261206/ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md) 是另一份独立命名的并行稿件。它在真实原始周期空间切片和真实 Perron 律上证明了局部比较草稿
\[
I-P^2\succeq e^{-2\beta|S|}(I-E_S),
\]
其中 \(E_S\) 是对 \(S\) 外坐标的真实条件期望。它还给出了较大的 \(S\) 所需支付的真实混合重叠系数。根端已全文读取，另有同模型审读核对单侧混合与双侧共同帽推导；该稿的局部执行记录没有由本轮从仓库字节复算。

这一结果限制了低物理能源可以具有的局部条件方差，但仍允许分散在整个区域的集体慢源。它与本轮正半步桥及 SL2/SL3 相互补充；相对框架占有率与局部条件刷新方差不是同一个量。该稿涉及 SD5 的坏行估计继续保留条件性，真实集体收缩仍 OPEN。它的一个成组原始来源返回单列保存，不并入本轮七项计数。

## 七、本轮验证与计数

| 程序 | 实际检查 | 证据等级 |
|---|---|---|
| 正半步桥 | 150 个分数 Wilson 核求值、216 个 Laplace 符号导数、4 组真实填充方形桥的两边际/条件方差核对 | 高精度或连续 Haar 谱求积诊断；正性由解析定理证明 |
| 冷真空准备 | 精确 \(\mathbb Q(\sqrt2)\) 的 \(h_1,h_2\)、系数与最高项递归；6 个实际连续群参数 | 精确有限代数与浮点谱诊断分开 |
| 有符号源 | 18 组精确谱支撑代数、16,380 个控制向量；精确源矩与尾常数；2,560 个冷 Gaussian 矩阵恒等式 | 精确有限检查与已知冷极限诊断分开 |
| 绕行物理谱 | 247 个精确表示恒等式、8 组向外有理 Bessel 标量区间；30 个保留角向块、105 个 score 求积 | 标量区间不被称为完整谱区间；其余浮点诊断 |

根端四程序重放的结果与冻结作者结果逐字节相同。图形只读取冻结结果或证明中的解析公式，未引入新的经验推断。完整日志、哈希、源文读取范围与同模型审读均随包保存。

7 个计数分别为 PK43-1、BP43-1、SL1、SL2、SL3、PC1、PC2。SL3 的全场固定阈值不是 SL2 四锚点结果的直接推论；其后续障碍和原文回攻独立记录。热核正性后的条件方差恒等式、BP 的四次修复和长时间推论、PC 的直接残差推论、参数点、来源刷新、审读、重放和发布全部计零。

**20 个配额仍缺 13 个。** 本轮没有外部独立模型审计、Lean 内核验证、完整四维 Wilson Gibbs 抽样或目标增长格点的全谱区间验收。历史账本和并发成果未被改写。

## 八、下一次回攻的确切问题

继续主攻 **P1-ACTUAL-RELATIVE-FRAME-SIGNED-LOSS** 与 **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**，并保留原生正残差及全部既有物理源门。

正半步桥已经允许在原始模型上写出真实条件方差。接下来要在完整三维周期空间切片、原始全部跨界磁面、真实 Perron 归一化下，沿规定弱耦合细化路径，在固定正物理时间 \(N(a)a\to\tau\) 证明
\[
\inf_{\substack{f\perp1\\\|f\|_{\pi_a}=1\\
f\ {\rm complete\ physical}}}
\langle f,(I-P_a^{N(a)})f\rangle
\ge\varepsilon_\tau>0,
\]
并支付所需物理体积范围、全部电中心通道和最终连续理论匹配。若先只处理低能窗，高能补空间也必须有真实预算。

本轮给出的三条限制使这一目标更具体：空间 Gram 的好占有率必须伴随真正的集体时间/源输运代价；局部冷真空的高精度必须有联合体积余项或足够的实际准备深度；局部磁面证书必须保留完整绕行源和内部表示尾。**这些附加动力学费用还没有被证明，物理质量间隙仍然 OPEN。**


