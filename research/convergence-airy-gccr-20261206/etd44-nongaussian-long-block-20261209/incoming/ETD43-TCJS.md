# ETD43-TCJS｜真实时间相干、磁种子失效与联合尺度

2026-12-09。工作起点为 ETD42-TBC 导航提交
09b434494a4fb1aa8c26fca410f9e54113dd3ead；过程中完整接入另一边的
[ETD43 条件方差报告](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/66aee05806622036bd6eec2b56ee8e5b82d9145d/research/convergence-airy-gccr-20261206/ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md)。
两份报告使用完整名称区分，互不覆盖，也不重复计数。

**发布前追加接入：** PR #1 随后披露尚未进入共享索引的
[ETD43-PHASE-RESPONSE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/80eb471246021fc86e2d274e01e9be60a3b6bed2/research/convergence-airy-gccr-20261206/etd43-phase-response-20261209/README.md)
和 [ETD44 隧穿下界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cc5605c3a7a51490b64a918e92a32c310f7c1130/research/convergence-airy-gccr-20261206/etd44-commuting-valley-tunnel-20261209/README.md)。
本轮完整读入并定向审阅，原文件按不可变提交字节保留。它们是另一边的研究返回，不计入本轮新增数。

**共享分支的最后接入：** 随后共享分支推进至 e008ecb38153443593d16f9566e94eccdf619335，
包含证明提交 8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b 的
[ETD43-PBSD 正桥与有符号动力学](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b/research/convergence-airy-gccr-20261206/ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md)。
旧 HEAD 的受保护更新未执行成功；本轮以新 HEAD 重建追加提交，保留其全部文件、导航历史和新增集体条件方差门。
BP43 与 JC、SL2/SL3 与 TT2 的逐对象去重记录随包保存；所有接入、审阅及共同基础均不增加本轮计数。

此后再收到共享 HEAD f6254eb43d5822c4df12efa8440e7f49f1d15de7，索引
[ETD43-JS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38b987e0e3e750641a4d71bb2af263c45e7538f8/research/convergence-airy-gccr-20261206/ETD43-JOINT-SCALING-NONABELIAN-BOUNDARY.md)。
本轮以这一最新完整树为发布基底，保留其闭合立方体、联合误差和有符号修复成果。
T1 与其 PB0 的完整时间块放置完全重合，均计零；局部 Gaussian score、真实磁种子比较、混合探针与不同几何的范围逐项记录，不将共同推导重复计数。

**本轮最直接的动力学返回：在一个真实、具有非阿贝尔交换子相互作用的有限 Wilson 图上，即使试探态精确保留全部空间磁 Gibbs 分布，它仍与真实传递真空渐近正交；少于次对数深度的真实时间传播也不能修复它。** 这一结论明确继承 SK7 的实际 Perron 局域化草稿输入。另一项完整有限图结果显示，真实低能激发可在全部指定局部磁—动能测试上接近真空，而真空消元仍失败。

相应正向推进是：精确非线性变换可以完全支付平面磁种子的 Gaussian 化误差；将正相干带压缩放在完整实际时间块之后，可以去掉误差预算中不必要的微观步数因子。两者都留下清楚的实际动力学任务，没有产生目标四维质量下界。

主门仍为 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING。
全文结论为 PROVED-DRAFT，带继承条件的部分逐项标出。
**四维物理质量间隙、同时连续极限与空间延伸保持 OPEN。**

完整证明、程序、检查日志、来源、去重及审阅见
[研究包](etd43-temporal-coherence-joint-scaling-20261209/README.md)。

## 1. 实际磁分布正确，仍不足以准备真实真空

对象是原始单点空间三环面的三个 SU(2) 链接及全部三个交换子面元，
保留完整 Gauss 物理空间。写单位四元数为 \(U_i=(u_{i0},u_i)\)，有精确作用

\[
 V(U)=2\sum_{i<j}|u_i\times u_j|^2,\quad
 M_\beta=e^{-\beta V/2},\quad A_\beta=M_\beta K_\beta M_\beta.
\]

这里 \(K_\beta\) 是原始正 Wilson 链接卷积，已经用各链接的 Haar 积分归一化。
设 \(\Omega_\beta\) 为实际正 Perron 真空。必须区分

\[
 d\mu_\beta=Z_\beta^{-1}e^{-\beta V}dU,\qquad
 d\pi_\beta=\Omega_\beta^2dU,\qquad
 \phi_\beta=M_\beta1/\sqrt{Z_\beta}.
\]

本轮直接在紧群 Haar 测度中，积分非中心的近交换管，并按最大四元数向量半径分割，证明

\[
 c_Z\beta^{-2}\le Z_\beta\le13\beta^{-2}.
\]

这是实际磁积分的双侧界，未将其替换成非紧矩阵积分。另一方面，继承 ETD38-SK7 的真实真空输入
\(\mathbb E_{\pi_\beta}\sum_i|u_i|\le C_\pi\beta^{-1/3}\)。
对于包含全部八个中心的事件 \(E_\delta=\{\max_i|u_i|\le\delta\}\)，

\[
 \mu_\beta(E_\delta)\le64c_Z^{-1}\beta^2\delta^9,\qquad
 \pi_\beta(E_\delta^c)\le C_\pi\beta^{-1/3}/\delta.
\]

取 \(\delta=\beta^{-7/30}\)，得到

\[
 \boxed{\operatorname{TV}(\mu_\beta,\pi_\beta)\ge1-C\beta^{-1/10}},
 \qquad
 \boxed{|\langle\phi_\beta,\Omega_\beta\rangle|^2\le C'\beta^{-1/10}}.
\]

磁 Gibbs 分布保留了非中心交换谷的体积；实际动能对横向非交换波动的代价改变了真空的权重。这个差别在对应的 U(1) 交换子图上不存在：其 \(V=0\)，磁种子与真空都精确为常数。

### 真实时间准备的必要深度

进一步支付原始 Wilson 动能增量落在角半径 \(1/(4\sqrt\beta)\) 小球的统一正概率，
在上述近交换管中直接积分，得到

\[
 \langle\phi_\beta,A_\beta\phi_\beta\rangle\ge c_0>0.
\]

显式常数约为 \(1.56\times10^{-22}\)，非常粗糙，只用于渐近结论。
令 \(\phi_{\beta,N}=A_\beta^N\phi_\beta/\|A_\beta^N\phi_\beta\|\)。
由 \(0\le A_\beta\le I\) 和实际谱概率测度上的 Jensen 不等式，

\[
 \boxed{|\langle\Omega_\beta,\phi_{\beta,N}\rangle|^2
 \le C'\beta^{-1/10}c_0^{-2N}}.
\]

故任意整数深度 \(N(\beta)=o(\log\beta)\) 仍有真空重叠趋于零。
这给出具体种子的必要时间代价，没有证明 \(O(\log\beta)\) 足够，也没有将单点图代入增长空间格。
完整证明及 SK7 输入范围见 [NI4](etd43-temporal-coherence-joint-scaling-20261209/nonabelian_ir/REPORT.md) §4。

## 2. 局部磁—动能联合测试仍不能认定真空

在原始填满 \(L\times L\) 面元的自由边界平面图上，
取真实第一物理激发态 \(\Psi_\beta\) 与真空 \(\Omega_\beta\)。
每个固定 \(L\) 的完整冷极限定理保证第一激发态最终单重，
因此有限 \(\beta\) 时二者严格正交。没有用未知近似真空替代这一正交关系。

对每个原始面元 \(p\)、链接 \(e\)，考察有界正探针

\[
 O_{p,e,\beta}(u,s)
 =e^{-u\beta D_p/2}K_{e,\beta}^{s}e^{-u\beta D_p/2},
 \quad u\ge0,\quad s\in\mathbb Z_{\ge0}.
\]

相邻 \(p,e\) 时它真正混合磁作用与时间动能。没有只检查纯动能、只检查磁边缘或删除共享链接。
在每个固定 \(L\) 先令 \(\beta\to\infty\)，完整 Gauss 标量第一激发态是最低空间正弦模式的三色径向二次 Hermite 态。
把其余全部模式积分后，得到精确比值

\[
 \frac{\langle\Psi,O\Psi\rangle}{\langle\Omega,O\Omega\rangle}
 =(1-\zeta-\eta)^2+\frac32(\eta-\zeta)^2,
 \qquad
 0\le\zeta+\eta\le\frac{2\pi(\sqrt2u+s)}{(L+1)^3}.
\]

归一化分母也已支付：

\[
 \langle\Omega,O\Omega\rangle
 \ge[(1+u)(1+s\sqrt6+su/4)]^{-3/2}>0.
\]

所以所有位置、固定有界参数范围内这些探针的相对期望差都是 \(O(L^{-3})\)。
但是完整传播在直径量级 \(N/(L+1)\to\tau>0\) 时仍给出

\[
 \frac{\lambda_1^N}{\lambda_0^N}\to e^{-2\pi\sqrt2\tau},\qquad
 q_{\rm defl}(\Psi_\beta)\to e^{2\pi\sqrt2\tau}>1.
\]

若用这一激发态作真空消元方向，真正真空仍完整留在余空间中。
该态在有序有限盒极限中具有有界物理能量，修复了旧相位反例未支付低能准入的问题。
**极限次序仍是固定 \(L\) 先取冷极限，再令 \(L\) 增长；尚未支付 \(\beta\asymp\log L\)。**
这也没有声称任意局部时空代数都无法区别两态。
与后来接入的 SL2/SL3 相比，同一平面模型、最低径向物理本征态、Haar 准入和冷极限谱是共同基础，计零。
TT2 保留的一项新增仅包括原始混合探针的完整正归一化、上述统一矩阵元比较，以及单独支付的 partial-\(K_e\) 强收敛。
它们属于同一类软集体源障碍，没有增加一种独立的质量生成机制。
详见 [TT2](etd43-temporal-coherence-joint-scaling-20261209/temporal_trial/TT2-MIXED-LOCAL-PROBES-MISS-THE-VACUUM.md)。

![局部混合探针与完整时间传播的不同表现](etd43-temporal-coherence-joint-scaling-20261209/figures/tt2_cold_controls.png)

图中灰线是全部位置的解析上界的浮点评估，青线左图是已检查位置的最大差异。
右图使用同一完整冷谱，\(N=\lceil(L+1)/2\rceil\)；错误消元比保持大于 1。
这是有序冷极限诊断，不是同时细化的四维谱数据。

## 3. 把 Gaussian 准备误差与实际动力学分开支付

### 3.1 单面元误差会积累为整个种子的正交

**晚到去重：** 本节 JC1 的局部 score、Gaussian 校准与乘积累积机制已包含在 JS-NG1 的更广私有星比较中。
本轮保留其平面磁种子的完整推导、精确常数和复算，但撤回 JC1 独立新增计数。

自由边界平面图的实际磁种子平方测度，在精确树规范与 Haar 积分后成为 \(M\) 份 Wilson 面元密度的乘积。
这只是该磁种子的精确性质，完整动能核仍然具有共享边相互作用。
将单面元作主值对数缩放并保留 Haar Jacobian，令 \(a_\beta\) 为它与标准三维 Gaussian 的亲和系数，则

\[
 a_\beta=1-\frac1{32\beta^2}+O(\beta^{-3}),\qquad
 -\log F_{\beta,M}
 =\frac{M}{16\beta^2}(1+O(\beta^{-1})).
\]

相对对数误差对任意增长 \(M\) 有效。实际 SU(2) Gaussian 试探态须限制并归一化到主值球；
其指数小的单面元修正不改变这一阈值。
在 \(M=L^2,\beta\asymp\log L\) 上，Gaussian 种子的整体重叠趋于零。
只调整 Gaussian 协方差仍留下不可消去的第四 Hermite 分量。

### 3.2 精确非线性变换可以完全修复种子

显式正 Jacobian 映射

\[
 T_\beta(y)=\left[1+\frac{|y|^2-3}{24\beta}\right]y
\]

将上述费用改善到
\(-\log F_{\beta,M}^{\rm tr}
 =2721M/(40960\beta^4)(1+O(\beta^{-1}))\)，但这仍不覆盖对数耦合路径。
进一步用实际 Wilson 径向 CDF 定义 \(Q_\beta=F_\beta^{-1}\circ F_G\)，得到

\[
 p_\beta(Q_\beta y)\det DQ_\beta(y)=\gamma(y).
\]

该映射与共同残余 SO(3) Gauss 作用交换，对所有有限 \(\beta,M\) 把实际磁种子精确变成 Gaussian。
完整实际传递核同时变成

\[
 \widetilde A(y,y')
 =Z_{\rm mag,\beta}^{M}\sqrt{\gamma_M(y)}
 k_{\rm actual,\beta}\!\left(U(Q_\beta y),U(Q_\beta y')\right)
 \sqrt{\gamma_M(y')}.
\]

所有共享动能、相位与非线性都保留在这个实际核中。变换没有使用未知真空；
也没有把三维空间切片中受 Bianchi 约束的全部面元独立 Gaussian 化。
另一边 BP43-1 比较的是热核特征标试探与真实 Perron 真空，并证明其指定族中每个固定修正阶的下一阶失配。
JC2 只完成显式一阶输运及已知磁种子的精确 CDF；没有证明该全阶 Perron 命题，也没有用坐标变换构造未知真空。
两者的乘积误差累积代数是共同工具，比较对象与支付的动力学量不同。
另与 JS-NG2 去重，显式一阶输运与弦坐标 Gaussian 拉回的首阶项相同，计零。
JC2 保留的一项返回聚焦精确 CDF、完整物理酉变换与实际动能核的保留；它不同于 JS-NG3 对 Haar 因子的正有理逼近及其薄层相对误差界。

### 3.3 细配置比较失败，不等于粗 holonomy 比较失败

同一实际平面磁测度的外边界 holonomy，精确服从单面元权重的 \(M\) 次群卷积。
完整表示界给出，令 \(z=e^{-M/(\beta+1)}\)，

\[
 \|f_{\beta,M}-1\|_2^2\le
 \frac{z(4-3z+z^2)}{(1-z)^3}.
\]

于是 \(M/(\beta+1)\to\infty\) 时粗 holonomy 趋于 Haar；
当 \(M/\beta\to t>0\) 时，整个密度一致趋于
\(\sum_{n\ge0}(n+1)e^{-tn(n+2)/2}\chi_n\)，且无限表示尾部已有显式预算。
这没有把 Wilson 权重假装成精确热半群。

以上三项的完整归一化、紧群尾界与证明见
[JC1–JC3](etd43-temporal-coherence-joint-scaling-20261209/joint_cold/README.md)。
它们解释了应该支付哪一种比较范数；平面卷积的 Abelian 对照也成立，不能单独产生四维非阿贝尔质量。

## 4. 原始三维环面必须保留的非阿贝尔集体坐标

无扭转周期空间格的平坦构型有三个交换 holonomy。
它们由 \(\theta\in(\mathbb R/2\pi\mathbb Z)^3\) 参数化，只有一个共同 Weyl 反号识别。
原始 Wilson Hessian 的完整带电频率为

\[
 \mu_\sigma(k)=4\sum_i
 \sin^2\frac{2\pi k_i+2\sigma\theta_i}{2L},
 \qquad \sigma=0,\pm1.
\]

规范零方向、残余 U(1)/SU(2) 投影和线性化 Bianchi 关系均保留。
一般背景与八个中心的 Hessian 秩不同，故不能将平面孤立极小值定理直接用于原始环面。

利用离散时间频率 \(\epsilon(s)=2\operatorname{arsinh}(\sqrt s/2)\)，
完整谐振法向参考的真空代价具有正绕行表示

\[
 \mathcal V_L(\theta)
 =2\sum_{w\ne0}c_L(w)[1-\cos(2w\cdot\theta)],
 \quad c_L(w)>0,\quad 0\le\mathcal V_L\le C/L,
\]

且

\[
 L\mathcal V_L(\theta)\longrightarrow
 \frac2{\pi^2}\sum_{w\ne0}\frac{1-\cos(2w\cdot\theta)}{|w|^4}
\]

对全部 \(\theta\) 一致。这是真实原始 Hessian 的离散时间谐振参考；
其与非线性 Wilson 算子的比较尚未完成，不能称为已证明的真实有效势。

该参考在中心达到最小，而中心恰好是不能继续消去四次模式的位置。
对实际常链接子流形及其诱导度量，冻结法向振子的遗漏四次能与谐振能之比为

\[
 \frac1{16\beta|\theta|^3}.
\]

因此 \(|\theta|\asymp\beta^{-1/3}\) 时四次相互作用与谐振部分同阶。
只有保留这一层、非零空间模式、全部中心扇区及它们的实际耦合，才能进入联合尺度比较。
子流形的几何恒等式不是对整个 Hilbert 空间的谱限制定理。
完整论证与既有有限体积文献的适用范围见
[NI1–NI3](etd43-temporal-coherence-joint-scaling-20261209/nonabelian_ir/REPORT.md)。

## 5. 把正相干带压缩放到完整物理时间块之后

沿用 ETD42-BW2 的实际动能倾斜，不增加新的动力学假设。令 \(T=G/\|G\|\)，
边界荷标签算子为 \(C_x\)。既有
\(\|C_x^kT^{1/2}\|^2\le M_{2k}\beta^k\)，\(k=1,2\)。
对任意 \(s\ge1\)，有支付定义域的显式分解

\[
 C_x^kT^{s/2}=(C_x^kT^{1/2})T^{(s-1)/2},
\]

所以同一荷矩控制适用于所有完整时间块，没有乘上 \(s\)。
使用原有正 Jackson 相干带平均 \(\mathcal J_{w_x,x}\)，得到

\[
 \boxed{
 \frac{\|G^N-\prod_x\mathcal J_{w_x,x}(G^N)\|}{\|G\|^N}
 \le C_J\beta\sum_x w_x^{-2}.}
\]

与逐微观步压缩相比，这里没有 \(N=\lceil t/a\rceil\) 的累积误差因子。
但它要求先处理完整实际 \(G^N\)，没有计算该核，也没有提供高效收缩算法。
所有荷标签、内部重数和电中心扇区仍然保留；正性是 Hilbert 算子正性。
若压缩后完整第二特征值比为 \(\widetilde q_N\)，误差为 \(\varepsilon<1\)，
则实际 \(q_N\le\widetilde q_N+\varepsilon\)。
**尚未得到所需的 \(\widetilde q_N<1-\varepsilon\) 一致裕量。**
详见 [T1](etd43-temporal-coherence-joint-scaling-20261209/T1-ACTUAL-TIME-BLOCK-COMPRESSION.md)。
这是既有机制的正确放置，计零个新增严格 ETD 循环。

## 6. 与并行条件方差路线共同推进

### PBSD 补上的正半步共同测度

最新 PK43-1 使用 Hartman 的 Bessel 比值无限可分性输入，并支付指数倾斜与完整表示尾部，得到
\[
 K_\beta^{t}=\int_0^\infty e^{-uC}\,\nu_{\beta,t}(du),
 \qquad C=-\Delta_{S^3},\quad t>0,
\]
其中 \(\nu_{\beta,t}\) 是实际概率测度。于是原始 Wilson 动能的分数次幂具有正坐标核。
令 \(V=K^{1/2}M\)，则 \(A=V^*V\)、\(G=VV^*\)，实际两种真空之间的共同正律为
\[
 d\Pi(x,y)=\lambda_0^{-1/2}\Omega_A(x)V(y,x)\Omega_G(y)\,dx\,dy.
\]
其条件期望算子满足 \(C_\Pi^*C_\Pi=P_A\)、\(C_\Pi C_\Pi^*=P_G\)，从而把真实传播损失写成实际条件方差。
这是另一边的新返回；本轮读入并检查适配代数，不重计，也不声称独立重证 Hartman 的完整原始证明。
它支付了共同测度的正性，尚未支付所有非真空源的集体条件方差下界。
T1 的 Jackson 相位平均另须区分：算子正性本身仍不保证平均后的坐标核非负。

并行 ETD43 对原始四维模型给出实际局部条件方差代价、部分有限补丁低能压制及条件非阿贝尔二阶创新；
它没有将局部结果提升为全部集体源的收缩。本轮完整读入并保全该文件，
对其中 R2/R4 做同团队定向审阅，不声称复算其本地未入库程序或审计其全部继承条件。

两边共同留下的具体任务是：在实际共同测度下，证明所有非真空物理低能源都以定量强度耦合到保留的集体时间创新，
或直接估计包含热边界相干、toron/四次层和完整重数的实际时间块第二特征值。
局部曲率正确、局部条件方差小、磁 Gibbs 种子正确、单步 Rayleigh 接近一，都不能单独替代这一步。
TT2 的探针与并行报告的条件方差不是同一个量；这里没有用前者否定后者的定理。

### 新到达的 ETD44：同一非阿贝尔有限图上的两个真实时间尺度

另一边进一步用完全交换路径的真实连续 Haar 管，支付全部动能核、内部磁权重、端点费用和 Perron 归一化，
再利用全部低能源与真空的共同中心帽占有，以及八中心立方图的完整方差比较，提出完整补空间下界。
结合继承 SK7 上界，在同一个单点三交换子模型中得到

\[
 \Delta_\chi=1-\lambda_{\chi,0}/\lambda_0
 =\exp[-\Theta(\sqrt\beta)]
 \qquad(\chi\ne1),
\]

完整物理非真空谱隙也具有这一指数阶；中性谱隙另有既有
\(\Theta(\beta^{-1/3})\) 尺度。这里匹配的是对数指数阶，并非精确作用量、前因子或七个扇区的相等。
本轮对其全部源占有、Haar 因子抵消、实际 Doob 核归一化与立方图常数做了定向冷审阅；
完整复核记录与程序复放范围见 [晚到接入](etd43-temporal-coherence-joint-scaling-20261209/LATE-INTAKE.md)。
SK3/SK7 继承输入仍保留草稿条件。

这一结果与 NI4 互补。NI4 的磁种子中心偶，真实时间传播保持该对称性，所以它的准备问题不能直接用七个非平凡电扇区的隧穿时间代替。
ETD44 控制的是完整物理补空间的最慢衰减；NI4 给出特定中心偶磁种子的准备障碍。
必须同时保留两者的源与扇区。

增长空间格的关键新费用已经明确：逐个细链接限制到小管会支付体积级指数，单点图的裸链接局域化量也不能搬到完整规范商上。
下一步应控制原始共同测度中的**相对粗 holonomy 通道权重**及全部物理源占有，
将其与条件方差和热边界相干路线结合。不能将固定单胞的指数阶直接解释为四维物理质量。

ETD43-PHASE-RESPONSE 的中心化相位 Rayleigh 商是完整第二特征值比的下方见证；
它可检测慢源，但不能提供所需的谱隙上方验收。其与 TT1 的去重及一个不影响结论的 precision 命名问题也已记录。

## 7. 验证、计数与未完成事项

本轮程序分为精确有理数恒等式、连续 Haar 数值积分、完整有限图的浮点截断诊断和原始面元几何检查。
没有将浮点误差当作区间证书。最终运行状态、文件 SHA256 和冻结副本复放以
[检查记录](etd43-temporal-coherence-joint-scaling-20261209/CHECK-RECORD.md)、
[复放记录](etd43-temporal-coherence-joint-scaling-20261209/REPLAY.json) 为准。

最终严格去重保留 **6 项**：收窄后的 JC2、JC3、NI1、合并的 NI2/NI3、NI4、TT2。
JC1 因晚到 JS-NG1 的实质重合撤回新增计数；JC2 的共同首阶项、T1/PB0、TT1、NI4 的时间深度加强、旧 SK4/SK7、共同本征态与冷谱、并行报告、来源刷新、审阅和数值参数均不另计。
相对 20 项目标仍缺 **14 项**，没有宣称达标。冻结子包的历史账本未被改写；最终公共计数以根目录 EVENT-LEDGER.json 为准。

审阅来自本次同团队代理与根代理；没有外部独立模型复核、Lean 验证、完整四维 Gibbs 抽样或目标四维谱证书。
新增结果精确限制了真空准备路线，并支付了几项原先隐藏的比较费用。
**产生体积与格距一致的非零物理质量尺度的非微扰输入仍然开放。**

