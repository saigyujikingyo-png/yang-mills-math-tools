# ETD38｜完整物理低能源、局部 Gram 响应与空间压缩边界

2026-12-09。从实际研究分支 `fec2cdf76673dd65e90b7c738928c70026acb23c`
继续，发表前已接入并保留 ETD36-LER、ETD37 边界荷拼接及其导航提交
`1bdbe96df246fdcef722991d5b8fe195329328b1`。工作目录仍保留起始编号
`etd37-physical-compression-20261209`，本轮公开编号为 **ETD38**。

**本轮推进了两项实际动力学接口：完整低能物理源现在能支付局部空间曲率的指数尾界，以及源依赖私有链接时的 Gram 逆矩阵响应；同时，中性真空补空间已经接入一个真正正测度上的有符号交换核。**
我们还证明了局部交换和空间表示截断的明确障碍，避免把辅助结构的简化当成物理谱收缩。

所有新解析结论为 **PROVED-DRAFT**。本轮没有证明格距一致的四维物理谱收缩，
**Yang–Mills 连续极限质量间隙仍为 OPEN**。

## 入口与实际研究计数

- [完整研究包](etd37-physical-compression-20261209/README.md)
- [逐事件台账与严格去重](etd37-physical-compression-20261209/EVENT-LEDGER.json)
- [冻结程序重跑](etd37-physical-compression-20261209/REPLAY.json)
- [验证范围](etd37-physical-compression-20261209/CHECK-RECORD.md)
- [交叉冷读及修正](etd37-physical-compression-20261209/REVIEW.md)
- [并发接合](etd37-physical-compression-20261209/CONCURRENT-INTEGRATION.md)
- [下一项实际输入](etd37-physical-compression-20261209/OPEN-INPUTS.md)

本轮保存 21 次实际障碍—检索—返回过程，严格去重后保留 **20 项新返回**：R1–R5、SD1–SD5、SN1–SN5、SC2–SC6。SC1 的边界荷预算与晚到 ETD37 重合，记零；SC4 的已有荷跃迁规则、SC5 的已有八字图分解也记零。SC6 是去重后新触发的真实截断障碍再攻击。源刷新、代码检查、冷读、直接推论、并发接合和发表不计新事件；这也不是二十项文献首创或二十次外部模型调用。原来各轮的计数及缺额不因本轮而更改。

## 一、先固定真实物理对象

在原始有限空间三环面上，保留所有链接和空间磁面元、完整 Gauss 投影及电扇区。用共同标量归一化后的真实正转移写作

\[
A=M P_G K_\beta M,\qquad
H=-a^{-1}\log(A/\lambda_0),\qquad
d\pi=\Omega^2dU,
\]

其中 \(\lambda_0\) 和 \(\Omega\) 是其真实 Perron 根和单位真空向量。
固定物理能量阈值 \(E\)，取完整窗口

\[
\mathcal H_E={\bf1}_{[0,E]}(H)\mathcal H_{\rm phys},\qquad
F=\psi/\Omega,\quad\psi\in\mathcal H_E.
\]

于是 \(\|F\|_{L^2(\pi)}=\|\psi\|_{L^2(dU)}\)。以下源估计覆盖该窗口的**所有线性组合**，因此也是完整源 Gram 的二次型估计；没有按源基底的维数做联合界。它们不是任意局部条件源或任意双端点乘积源的结论。

## 二、中性激发现在也有真正的有符号正测度表示

[R1 完整证明](etd37-physical-compression-20261209/root/PHYSICAL-EXCHANGE.md) 取实际 \(N\) 步 Doob 密度

\[
p(x,y)=\frac{A^N(x,y)}{\lambda_0^N\Omega(x)\Omega(y)}.
\]

对两个完整副本取无序配置对，参考边际是 \(\bar\pi\)，即 \(\pi^{\otimes2}\) 的推前。在选定代表上定义

\[
a=p(x_1,y_1)p(x_2,y_2),\qquad
b=p(x_1,y_2)p(x_2,y_1).
\]

两个匹配标签的真实正密度为 \(a/2,b/2\)。偶核与有符号核分别为

\[
Q=\frac{a+b}{2},\qquad S=\frac{a-b}{2},\qquad
\xi=\frac{a-b}{a+b}.
\]

由完整反对称张量谱，得到精确恒等式

\[
\boxed{\|S\|=\|P-\Pi\|=(\lambda_1/\lambda_0)^N.}
\tag{1}
\]

这覆盖全部非真空物理模式，尤其包括此前不能直接视为有界符号标记的**中性激发**。有符号后验也无需未知的 Perron 分母：

\[
\xi=\tanh\!\left[\frac12\log
\frac{A^N(x_1,y_1)A^N(x_2,y_2)}
{A^N(x_1,y_2)A^N(x_2,y_1)}\right].
\tag{2}
\]

真实外部测度仍含真空和磁作用。单步的磁端点因子只在交叉比内抵消；不能据此删去磁动力学。对合法 Perron 帽也构造了自己的精确边际，而非假设帽测度等于真空测度。

式 (1) 是严格准入，不是收缩证明。事实上 \(\|Q-\bar\Pi\|\) 也等于原始物理非真空范数；先假设偶核快速混合会循环使用目标结论。

## 三、完整物理源的梯度和局部曲率可以直接付价

### 1. 原始波函数与真空归一化源的两个不同预算

[SD1–SD2](etd37-physical-compression-20261209/source_dynamics/README.md) 在 \(\beta\ge1\) 下，从真实动力学特征像、带权积分分部和球面 Sobolev 机制，得到每条原始空间链接的 \(O(\beta)\) 波函数梯度二次型界，以及任意链接集合 \(T\) 上相对 Haar 的边际熵预算 \(O(|T|\log\beta)\)。这些界针对 \(\psi\)，不混同于 \(F\)。

[SN1](etd37-physical-compression-20261209/signed_neutral/REPORT.md) 则直接微分真实 Doob 条件律。单步满足

\[
\nabla_e PF=\beta\operatorname{Cov}(F,Z_e),\qquad |Z_e|\le1.
\]

对整个物理窗口，由 \(F=Pg\)、\(\|g\|^2\le e^{2aE}\|F\|^2\) 得到

\[
\boxed{\int|\nabla_eF|^2d\pi
\le\beta^2(e^{2aE}-1)\|F\|^2.}
\tag{3}
\]

固定 \(E\)、\(\beta=O(\log(1/a))\) 时，单条链接的预算为 \(O(a\beta^2)\)。求和仍需支付链接数，式 (3) 不能直接变成体积一致的 Poincare 不等式。

SN2 进一步把原始条件分数投影到真正的 Gauss 商，证明缺失规范信息给出正的协方差差，并在实际奇异 Fisher 度量中得到完整源二次型控制。纯规范单开链接的物理 Fisher 信息恰为零，虽然原始坐标 Fisher 信息严格为正。未知的集体物理度量仍需估计。

### 2. 局部和联合空间亏损的指数尾界

SD3 先证明磁耦合倾斜的完整窗口算子不等式。取有界、非负、规范不变的原始空间面元亏损和 \(D\)，以及 \(s\ge0\)，
\(A_s=e^{sD/2}Ae^{sD/2}\)，\(Q_\theta\) 为 \([\theta\lambda_0,\lambda_0]\) 窗口，则

\[
Q_\theta e^{sD}Q_\theta\preceq
\frac{\lambda_0(A_s)}{\theta\lambda_0(A)}Q_\theta.
\tag{4}
\]

SD4 用相同时间耦合的实际周期 Wilson 配分函数比支付 Perron 比率。SD5 再在**源自由的实际 Wilson 测度**上做空间反射，最后才用式 (4) 回到带源空间。

明确限定无扭曲、未钉扎、\(\beta\ge1\)，空间周期和块边长 \(\ell\ge4\) 为二的幂，且 \(2\ell\) 不超过任一周期。令 \(D_b\) 是全部顶点严格位于闭块内部的原始空间面元的总亏损。任意选定块集 \(I\) 和单位 \(\psi\in\mathcal H_E\) 满足

\[
\boxed{\mathbb E_{|\psi|^2dU}
\exp\!\left(\frac\beta2\sum_{b\in I}D_b\right)
\le e^{aE}\exp(K_0|I|\ell^3),}
\tag{5}
\]

其中 \(K_0=57.8018694682\ldots\) 有明确解析表达。因此

\[
\boxed{\Pr_{|\psi|^2dU}(D_b\ge d\ell^3\ \forall b\in I)
\le\min\{1,e^{aE-|I|\ell^3(\beta d/2-K_0)}\}.}
\tag{6}
\]

这是相互作用实际测度下的联合界，没有假设块独立；源窗口只付一次 \(e^{aE}\)。证明继承 ETD30 的周期闭合树配分函数界，保留其 PROVED-DRAFT 状态，未把继承定理标成独立认证。块边界的原始作用保留；八种平移网格可覆盖全部空间面元，但此处单网格公式不自动包含所有时空 staple。

## 四、解除“源必须避开私有链接”的限制，并支付混合响应

ETD35 已有四锚点冗余 Gram 的逆矩估计，本轮不重新计数它的几何机制。[SN3–SN5](etd37-physical-compression-20261209/signed_neutral/REPORT.md) 的推进是把它接到**实际完整低能物理源**，并支付源与逆矩阵的混合导数。

设四条私有链接互不共面，锚点路径和 stem 满足原有几何合同，定义

\[
B_i=I-\operatorname{Ad}A_i,\qquad
\mathsf G=\sum_{i=1}^4B_iB_i^{\mathsf T},\qquad
w=\lambda_{\min}(\mathsf G)^{-1}.
\]

把真实 Perron 方程代回 Doob 行核后，在真实潜变量和外部构型条件下，四条私有链接是归一化的连续 von Mises–Fisher 乘积；每条场强不超过 \(6\beta\)，来自四个空间 staple 和两个时间因子。实际外部律是正混合，未被独立参考律替代。

得到 \(Pw^p\le J_pC_\beta^p\)，其中 \(0<p<2\)、\(C_\beta=32(1+6\beta)\)，以及

\[
\boxed{\int w^p|F|^2d\pi
\le e^{2aE}J_pC_\beta^p\|F\|^2.}
\tag{7}
\]

这里 \(F\) **可以依赖那四条私有链接**。\(J_1=2\log2\)，因此均值逆矩阵价格为 \(O(\beta)\)。式 (7) 是一端点插入形式的全源矩阵界，不是任意双端点乘积源 Gram 的统一界。

单独的式 (3)、(7) 还不能相乘。SN4 将 \(w\le R\) 与 \(w>R\) 分开，保留实际条件方差和反向转移，优化阈值后证明

\[
\boxed{\int w|\nabla_eF|^2d\pi
\le C_{p,E}\,\beta^3a^{1-1/p}\|F\|^2,
\qquad1<p<2,}
\tag{8}
\]

沿固定能量的对数耦合细化路径成立。取 \(p=3/2\) 是 \(O(\beta^3a^{1/3})\to0\)。这项混合响应没有使用源与失配的独立性。

SN5 构造实际平滑向量场

\[
v=B^{\mathsf T}(\mathsf G+\varepsilon I)^{-1}b,
\qquad b=\operatorname{Im}A_1,
\]

只移动原始四条私有链接，并支付真实 \(\pi\) 的散度和 Jacobian。取 \(\varepsilon=\beta^{-2}\)、流参数 \(|s|\le c\beta^{-2}\)，其源加权响应缺陷为 \(O(\beta^{-p})\)，源位移范数为 \(O(\beta^{-1/2}a^{1/6})\)（\(p=3/2\)）。这是一个可控的**局部短步**。它尊重中心，尚未改变目标符号；把短步累积成有限符号变换的代价仍未支付。

## 五、真正的物理交换仍有两个不能跳过的障碍

[R2](etd37-physical-compression-20261209/root/ABELIAN-EXCHANGE-SIGN.md) 在连续 \(U(1)\) 四链接 Wilson 方格上，以三个相差 \(2\pi/3\) 的 holonomy 构造精确负交换三角。所有规范不变 holonomy 都可交换，磁因子和真空归一化完整保留。因此负交换环不能单独识别非阿贝尔动力学。

[R3](etd37-physical-compression-20261209/root/MATCHING-LOCK-MASSIVE.md) 的有质量 Gaussian 对照更强：\(d\) 个完整物理自由度的实际转移满足 \(\|S_d\|=\rho<1\)，但真实全局匹配后验满足

\[
1-\mathbb E|\xi|\le(1-\rho^2)^{d/2},\qquad
\Pr(|\xi|\le1-\epsilon)\le\frac{(1-\rho^2)^{d/2}}\epsilon.
\tag{9}
\]

例如 \(\rho=1/2,d=100\) 时，不确定性上界约 \(5.66\times10^{-7}\)，完整谱范数仍为 \(1/2\)。这是真实典型律的锁定，不是稀有坐标上确界，也没有原始规范坐标伪影。

尝试改成局部交换时，[R4](etd37-physical-compression-20261209/root/GAUSS-PARTIAL-SWAP.md) 给出精确物理压缩：边界荷 \(q,r\) 不匹配时为零；匹配时

\[
C_L|_{q,q}=D_q^{-1}\operatorname{Swap}_{\mathcal M_L},
\qquad D_q=\prod_v(q_v+1).
\tag{10}
\]

所以它一般不是 \(\mathbb Z_2\) 对合。即使保留这个正确压缩算子，[R5](etd37-physical-compression-20261209/root/MAGNETIC-SWAP-COMMUTATOR.md) 仍在完整连续 SU(2) 单方格转移上证明
\(\langle0,1|[C_L,A\otimes A]|0,0\rangle=-f_0f_1<0\)。这里纯动力学卷积与 \(C_L\) 可交换，加入原始磁作用后才产生新障碍。局部随机更新因此不能直接代替原始物理时间传播。

## 六、空间压缩必须适应真实磁动力学

[SC2–SC6](etd37-physical-compression-20261209/spatial_compression/README.md) 区分表示结构、压缩误差与真实低能谱。

SC2 将已知四自旋重耦合矩阵嵌入原始周期立方格的十四条链接，并保留原始磁乘子。相交切割的荷投影 \(P,Q\) 满足 \(\|[P,Q]\|=\sqrt3/4\)；未经论证的顺序压缩会得到非自伴算子。这个完整磁作用见证不声称位于指定低能窗口。SC3 则证明嵌套或不交的切割族可以同时投影，并保留每个切割的算子 Schmidt 秩界。局部独立条件数不随树深额外增长，但内部乘数空间仍可无限维。

SC4 的新部分不是已有的荷跃迁带宽，而是实际高荷尾部与相对磁近似的联合余项：在正文合同下，归一化交叉块满足

\[
(\bar C-\bar C_D)^*(\bar C-\bar C_D)
\preceq\eta^2\delta\kappa^{-1}\bar M_D.
\tag{11}
\]

因此交叉余项有 \(\eta\sqrt\delta\) 的价格，而不是直接支付全部磁乘子的最大值。保留的内部算子仍需完整控制。

SC5–SC6 对两个完整小图证明了**全 Hilbert–Schmidt 核极限**，没有只取有限表示后猜测尾部：两个共顶点方格的完整非真空比率在 \(\beta\to\infty\) 时趋于
\((3-2\sqrt2)^2\approx0.0294373\)；两个共享一条边的相邻方格趋于
\(((5-\sqrt{21})/2)^2\approx0.0435608\)。全部物理角向模式都包含在内。它们是固定有限图上的弱耦合谱定理，不能外推到增长四维格点。

SC6 在第二个实际共享边图上进一步证明，若边界荷仅保留 \(m\le J\)，则

\[
\|A_J\|\le d_Jz_\beta,\qquad
d_J=\sum_{n=0}^J(n+1)^2,\qquad
z_\beta=e^{-\beta}\frac{2I_1(\beta)}\beta
\asymp\beta^{-3/2}.
\tag{12}
\]

同一完整磁转移的 Perron 根有正的一致下界。因此 \(J=o(\sqrt\beta)\) 时，截断保留的 Perron 相对权重趋零，实际相对算子误差趋于一；这与固定阈值以上的真实物理谱维数有界同时成立。**低能谱维数小，并不保证原始边界表示标签能截得同样低。**

## 七、验证与下一主攻

本包保存原始程序、结果、执行日志、冻结重跑、逐文件哈希、同团队交叉冷读和并发去重。精确有理代数/整数几何与浮点连续积分诊断分别标注；全部详细执行范围见 CHECK-RECORD。小图数值不冒充四维 Gibbs 抽样，浮点 PSD 检查不冒充区间谱认证。

新的伴随主攻是 **P1-PHYSICAL-WINDOW-SIGNED-LOCAL-TRANSPORT**：把真实传输后的有符号源矩阵接到已证明的物理窗口二次型预算，并以有用的累计价格获得相位改变或完整有符号算子收缩。式 (1) 已支付中性准入，式 (5)–(8) 支付了部分实际源几何；剩余的相位、全源完成、固定物理时间及空间规模仍属动力学问题。

并行的实际热核残差、正磁余项、边界荷拼接接口全部保留。本轮没有外部独立模型/人类同行审稿、Lean 内核验证、完整相互作用四维 Gibbs 抽样或增长格点上的严格谱证书。继承的 ETD11 概率尾界未在此独立审计，也未被默认为已证来闭合质量间隙。
