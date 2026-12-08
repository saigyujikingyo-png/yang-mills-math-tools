# ETD34-PHYSICAL-SIGNED20｜真实物理通道、有符号幂与源归一化

2026-12-08。初始 live 基线 `afbccabc773be13c5164844eda5b67dc888bc015`；
写入前已保留并行开放桥结果 `5f0f9b7cef0a39c33ccd5832fc53e4808fc27c54`。
本包与 `ETD34-OPEN-BRIDGE-PINNED-SPECTRAL-MATCH.md` 是不同的研究贡献。

**本轮完成四条相互衔接研究链，共 20 个去重后的“障碍—公开原始证明机制—实质回攻”循环。
核心进展是把有符号方法接入真实 Gauss 投影后的电通量传播，并给出包含全部物理态的有限谱证书。
实际四维弱耦合模型上的一致收缩、完整连续场源匹配、空间延伸和质量间隙仍为 OPEN。**

全部新解析结论标记为 **PROVED-DRAFT**。同模型不同任务的冷复核不等于外部独立模型或人类同行评审。
数值、组合和有理数检查的范围见 [CHECK-RECORD.md](CHECK-RECORD.md)；
完整循环账本见 [EVENT-LEDGER.json](EVENT-LEDGER.json)。继承结果、重复发现、复核、重跑和发布均不增加循环数。

## 一、从局部端点奇偶进入真实物理电通量通道

固定有限空间格、正耦合和一个静态磁背景。令

\[
 A=P_G M K M P_G,\quad A\Omega=\lambda_0\Omega,\quad
 d\pi=\Omega^2dU,
 \qquad P_N=\Omega^{-1}(A/\lambda_0)^N\Omega .
\]

这里 P_G 是实际连续 Gauss 积分，M 保留完整空间 Wilson 指数，K 保留真实时间链接卷积。
局部非 Gauss 色荷与全局电中心扇区保持区分。A 的非物理零空间不算作物理激发。

对三个全局中心变换构成的 H=(Z2)^3，先在原始链接空间取可测中心截面 r_y。
由真实真空 Doob 密度 p_N 定义同一个正联合测度

\[
 d\nu_N(y,z,h)=\frac1{|H|}p_N(r_y,C_h r_z)
                 \,d\bar\pi(y)d\bar\pi(z).
\]

每个中心字符 chi 给出

\[
 S_\chi(y,z)=\frac1{|H|}\sum_{h\in H}\chi(h)p_N(r_y,C_h r_z),
 \qquad Q=S_1,\qquad |S_\chi|\le Q.
\]

[R2](root/R2-PHYSICAL-CENTER-QUOTIENT.md) 证明精确酉对应：S_chi 就是实际物理电通量扇区的 N 步传播，
而 Q 的常数正交补对应中性物理激发。更换中心截面只使 S_chi 作符号共轭，闭环相位和绝对行损失不变。
因此它可接收真正的有符号循环估计，也不会重新引入 ETD27 已排除的原始链接规范伪锁定。

这个 h 是开放传播的相对中心粘合变量；它不是把原来的磁类别 m 改名。
二者通过实际带中心插入的迹和离散 Fourier 投影相联系。不能无条件写成原来的 b_iso=E_nu chi。

## 二、一次内部切割控制全部物理谱

[R1](root/R1-SINGLE-CUT-PHYSICAL-SPECTRUM.md) 使用 ETD12 已有的正多项式 p_(beta,J)，
只在奇数时间块 N=2q+1 的中间一次动能交叉处替换 K，得到

\[
 F_{N,J}=A^q A_J A^q,\qquad
 \kappa=(1-r_J)^E,\quad r_J=\Pr\{\mathrm{Pois}(2\beta)>J\},
 \quad\epsilon=1-\kappa.
\]

被省略的 SU(2) 字符展开本身正定，因而得到两个分别证明的结论：

\[
 \kappa A^N(U,V)\le F_{N,J}(U,V)\le A^N(U,V),\qquad
 0\preceq F_{N,J}\preceq A^N.
\]

第一项是点态比较，第二项是二次型比较；前者本身不能推出后者。它们共同给出

\[
 \boxed{\|A^N-F_{N,J}\|\le\epsilon\lambda_0^N.}
\]

中间一次切割的误差不乘 N，完整磁相互作用和两侧真实半块积分仍在 F 内。
若 a_j 是 F 的有序特征值，lambda_j 是 A 的完整物理特征值，则

\[
 \boxed{\kappa\frac{a_j}{a_0}
 \le\left(\frac{\lambda_j}{\lambda_0}\right)^N
 \le\min\left(1,\frac{a_j}{a_0}+\epsilon\right).}
\]

超过有限秩的所有物理态，其归一化 N 步特征值都不超过 epsilon。
中性第二特征值与全部七个非平凡电通量扇区均被覆盖，无需先证明高纯度的热迹。
近似真空与真实真空不必相等，完整 min–max 比较支付了这一点。

该有限谱等于包含所有允许 intertwiner 的真实传播 Gram 矩阵谱：

\[
 H_{\alpha\gamma}=\sqrt{k_\alpha k_\gamma}
 \langle M\phi_\alpha,A^{N-1}M\phi_\gamma\rangle.
\]

这个矩阵包含原始相互作用动力学；写出它并不等于已计算其一致谱隙。

### 未知真空可以用带显式价格的共同帽替代

[R3](root/R3-PAID-PERRON-CAP.md) 取 F 的严格正 Perron 向量 u。
令 L=A^N，则原始行比值满足

\[
 a_0\le r(U)=\frac{Lu(U)}{u(U)}\le\frac{a_0}{\kappa}.
\]

用真实联合密度 u(U)L(U,V)u(V) 归一化，得到同一个可逆正测度；其 Haar 表示为
B_u=r^(-1/2)Lr^(-1/2)。广义 min–max 给出

\[
 \boxed{q_{\rm physical}\le\min(1,q_u/\kappa),}
\]

其中 q_u 同时包含中性第二特征值和全部电中心扇区。这避免了“必须先知道真空才可研究真空谱”的循环，
但保留了两个真实行归一化因子和 kappa 的价格。

### 可以完成为有理数证书，但计算代价仍在

[R4](root/R4-RATIONAL-PHYSICAL-REALIZATION.md) 对剩余半块作反射对称的正多项式完成。
若 c 是所有新增替换因子的乘积下界，d=1-c kappa，则有限完整物理矩阵的特征值 t_j 满足

\[
 \left(\frac{\lambda_j}{\lambda_0}\right)^N\le t_j/t_0+d.
\]

全部链接及 Gauss 积分用精确 S3 单项式矩计算；先对有限端点多项式空间作真实规范与中心投影，
再用精确 Gram 消去线性依赖。对于有理 beta，移除一个公共正指数标量后得到有理数矩阵对 (H,G)。
因此可以用精确惯性检验、一个中性 Rayleigh 下界 ell 和非真空上界 v 验收

\[
 \boxed{v/\ell+d<1.}
\]

这里没有未计算的表示尾态。新增半块近似的成本已经按时间长度计入 c；
并不声称整个数值构造的成本与时间长度无关，也没有在目标四维细化族上实际验收这一不等式。

## 三、有符号幂保留路径之间的抵消

[CP1](cycle_physics/CP1-SIGNED-POWER.md) 对真实同一测度的有符号算子 T 定义

\[
 B=T^*T,\qquad u_k=|B^k|1,\qquad h_k=1-u_k.
\]

关键次序是先形成 B^k，再取绝对值。正谱 Jensen 和真实边缘上的 Schur 估计给出

\[
 \boxed{\|Tf\|^2\le
 \|f\|^{2-2/k}\left(\int u_k|f|^2d\pi\right)^{1/k}
 \le\|f\|^2-\frac1k\int h_k|f|^2d\pi.}
\]

这保留不同内部路径共享端点时的抵消。相同的实际负循环占有率输入，其线性价格由原先 1/(2k^2)
改善为 1/k；保留完整 k 次根可以更强。不能再次叠加已经使用过的 killing 能量。

[CP2](cycle_physics/CP2-CUTOFF-DEPTH.md) 在完整原作用但特定外部场精确抵消的转子条件核中，支付全部表示尾部，证明

\[
 r=\left(I_2(\beta)/I_1(\beta)\right)^{2w},\qquad
 \|T\|^2\le r(4\sqrt M)^{1/k}\le\sqrt r<1
\]

只需 k>=2 log(4 sqrt M)/|log r|。这在对数循环深度保住固定收缩，
是对循环证书的改善，不是重新发现该条件转子的已知精确谱。
例 beta=32,w=8,M=1024,k=13 给出收缩损失至少 0.3571774；其已知精确损失为 0.533175。

这些条件转子的端点提升奇偶不能替代原始磁类别或真实物理电中心通道。
真正接入物理模型的是 R2/R3 给出的同一测度算子。若其实际每行有 h_k>=eta，
则电扇区可得到 kappa^(-1)(1-eta)^(1/(2k))；中性常数正交补仍须单独控制。
平均 h_k 小或大都不能擅自替代完整源空间上的范数条件。

## 四、通常外部场仍会钉住稀疏走廊

[CP3](cycle_physics/CP3-COHERENT-CAPS.md) 先保留完整一致端帽，
[CP4](cycle_physics/CP4-ACTUAL-COVARIANT-CAPS.md) 再用已支付的原始 Wilson 无源平均能量定理证明实际典型性。
对每个走廊端点的五个外部修正 staple，设 B_e=beta sum_i v_ei。
若原始 E delta_p<=epsilon_(beta,V)，则两端各有至少 M/2 个 |B_e|>=4 beta 的概率不小于
1-20 epsilon_(beta,V)。不需要外部独立抽样、反射正性或历史 ETD11 联合尾界。

在此真实外部事件上，完整条件 Haar 积分给出

\[
 q_\beta=\frac{F_0(\beta)}{F_0(3\beta)},\qquad
 \boxed{\|T_R\|^2\ge(1-4q_\beta^{M/2})_+^2,\qquad
 \int h_{k,R}d\pi_R\le8kq_\beta^{M/2}.}
\]

这个记录由 B_e dot u_e 定义，规范变换和中心截面变化不会制造其范数。
增加稀疏走廊的内部长度不能消除冻结端帽保存的信息。
[CP5](cycle_physics/CP5-PRIVATE-BOUNDARY-THRESHOLD.md) 进一步处理四个外部面元与任意两个相互作用内部面元，
支付非共线场，并展示该外场支配论证在三对三时可失效。

结论限于这类私有变量几何和辅助奇偶通道。它没有排除完整横截面、完整多接缝或真实物理通道的集体收缩。

## 五、稀疏裸源的快速衰减可能来自紫外谱逃逸

[PS1](physical_sources/PS1-PHYSICAL-SPECTRAL-ESCAPE.md) 在固定空间格先取真实时间真空极限，
把原始一层粗网格条件 Haar 化提升到物理传递算子。对指定粗网格裸 holonomy 的全部中心化物理 L2 函数，
若 Pi_Gamma 是其实际真空正交投影，得到

\[
 \|P\Pi_\Gamma\|\le\delta_\Gamma,
 \qquad
 \boxed{\|E_{[0,E]}\Pi_\Gamma\|\le e^{aE}\delta_\Gamma.}
\]

于是每个单位裸源的平均物理能量至少 a^(-1)log(1/delta_Gamma)。
这说明该源族可能离低能物理态越来越远，不能把裸源快速衰减当作完整物理质量间隙。

[PS2](physical_sources/PS2-FILTERED-SOURCE-GRAM.md) 保留真实时间滤波的 Gram

\[
 G_\tau=F^*e^{-2\tau H}F\preceq\delta_\Gamma^2G_0.
\]

只有相对 G_tau 的误差才能直接控制归一化物理谱；相对 G0 的小加法误差还须支付真实最小 Gram 值。
严格正可逆有限对照展示：裸观测几乎无相关，正确滤波与归一化后仍能恢复任意慢的模态。

[PS3](physical_sources/PS3-MAXWELL-PERIMETER-CONTROL.md) 给出规范不变的自由 Maxwell 对照：
消去空间平滑宽度时，裸环相位趋于 Haar、归一化固定时间相关趋零；
保持正的物理空间宽度时，复杂环源保留 t^(-4)、实环源保留 t^(-8) 的无质量尾部。
它是逻辑检验，不是把非阿贝尔 Wilson 场替换为高斯场。

[新 PS4](physical_sources/PS4-POSITIVE-HALF-FLOW-PRICE.md) 对真实四维 SU(2) 流证明影响矩阵界
||D_f Phi_tau(U)_e||<=(exp(tau N))_ef，N 的行和为 24。
将流后源投影到原始正时间半空间的真实条件期望，其误差不超过
pi L_S sum_(n>=d)(24 tau)^n/n!，并显式支付物理反射 Gram。
固定物理流时间时 tau~a^(-2)，这个最坏情形证书不能在 d~a^(-1) 内给出小误差。

[PS5](physical_sources/PS5-SPATIAL-FLOW-SOURCE-LAW.md) 使用空间流保留正时间源结构，
给出实际 SU(2) Jacobian 系数 12、全局 Hessian 界 16 和源导数价格 exp(32|tau|)。
完整推前测度上的源映射是酉变换，不会凭平滑动作创造谱隙。
一般酉对应和旧四维流反射反例已经存在于 ETD16，本轮明确不重复计数。

## 六、类别翻转的位移下界，以及它不能证明什么

令 Gamma 是目标类别翻转的正子耦合，质量 alpha，两个边缘都被同一原始 Wilson 测度支配。
这是一项必须保留的实际接受质量条件。

[TD2–TD3](transport_dynamics/README.md) 通过原始面元和互不重叠的嵌套矩形边界，证明固定中心代表元下

\[
 \int C_{\rm geo}\,d\Gamma
 \ge\frac{\pi^2M\alpha}{32}\log(2R+3),\qquad
 (2R+1)^4\epsilon\le\alpha/8.
\]

在原始 epsilon=O(1/beta) 范围中可取 R~beta^(1/4)，给出 M log beta 的必需位移。
普通站点规范优化已经包含；这些环的物理宽度仍随格距趋零。
[TD4](transport_dynamics/TD4-SOURCE-ENTROPY.md) 在明确的受限 R2 原始测度下支付整块一次源熵，
H=o(sqrt beta) 时保留同一半径标度。

[TD5](transport_dynamics/TD5-INTRINSIC-CENTER-QUOTIENT.md) 再允许独立中心提升，得到真正 SO(3) 链接商距离的面积级下界

\[
 \int C_{\rm proj}\,d\Gamma
 \ge\frac{\pi^2M}{768}(\alpha-2\varepsilon_4)_+.
\]

其坏事件由单独说明范围的实际相关尾界支付，包含分支的闭合胞腔 Z2 二循环。
固定代表元下的对数增强并未被声称对任意中心提升成立。

最重要的反向检验是 [TD6](transport_dynamics/TD6-EXACT-WILSON-COUNTERCONTROL.md)：
完整二维 SU(2) Wilson 环面有精确字符缝合公式

\[
 Z_m=F_0(\beta)^{A_{\rm plaq}}
 \sum_{n\ge1}(-1)^{m(n-1)}(I_n(\beta)/I_1(\beta))^{A_{\rm plaq}}.
\]

它允许 b 趋零、最大类别反向耦合质量 1-|b| 趋一，同时所有此类耦合的必需几何位移仍发散。
所以位移下界本身不等于拒绝率、相对熵、混合障碍或禁闭；需要具体提议的真实运动/熵预算。

## 七、一个真实非阿贝尔符号对照

[R5](root/R5-PHYSICAL-COMMUTATOR-SIGN.md) 完整积分两回路单胞元的连续 SU(2)^2 Haar 测度。
令 W=Tr(UVU^(-1)V^(-1))/2，取三个规范不变、相互正交的物理字符源
f0=1、fa=chi_1(U)、fc=chi_1(U)chi_1(V)，其中 chi_1 是自旋一字符。
得到精确矩阵元

\[
 \boxed{\langle f_0,Wf_a\rangle=\tfrac14,\quad
 \langle f_a,Wf_c\rangle=\tfrac16,\quad
 \langle f_c,Wf_0\rangle=-\tfrac1{12}.}
\]

闭环乘积为 -1/288。支付完整指数余项后，在 0<gamma<=1/8，
exp(gamma W) 的对应三个矩阵元仍形成负号闭环；乘以真实正动能因子后符号保持。
单独改变这三个源的相位不能消去它，而 U(1) 的同一交换子恒等于一，该机制消失。

这确实来自非交换 holonomy 并经过物理 Haar 积分，但只对固定物理源族的逐个重定相不变；
一般酉基变换可以改变图边。它既不是任意基底下的符号问题定理，也没有证明四维弱耦合物理相位占有率。

## 八、二十循环与实际证据

| 链 | 五个计数事件 | 实际改变 |
|---|---|---|
| R | R1–R5 | 完整物理谱、真实中心商核、带帽归一化、有理数完成、非阿贝尔符号对照 |
| CP | CP1–CP5 | 保留有符号幂、完整转子尾部、完整端帽、原始外部典型性、更一般私有边界 |
| PS | PS1、PS2、PS3、新 PS4、PS5 | 物理谱逃逸、真实滤波 Gram、Maxwell 反例、正半空间流价格、定量空间流源预算 |
| TD | TD2–TD6 | 弥散位移、嵌套环增强、源熵、中心商内在下界、完整二维 Wilson 反向控制 |

TD1 的已有自适应稀疏映射障碍和旧 PS4 反射反例明确计零。
R1 的旧正多项式、PS5 的已有一般酉对应、并行开放桥的六项推导均未重算。
这是四条并行关联研究链，不是二十次外部模型调用。

四个程序的最后重跑、原始日志、输入/结果 SHA256 与精确/浮点范围见
[REPLAY.json](REPLAY.json)、[CHECK-RECORD.md](CHECK-RECORD.md)、[SHA256SUMS](SHA256SUMS)。
内部冷复核与修订见 [REVIEW.md](REVIEW.md)。
公开源与三个实验室的有限范围重新读取见 [SOURCE-INDEX.md](SOURCE-INDEX.md)。
完整 Wilson Gibbs 抽样、区间谱计算、Lean 内核验证和外部独立模型评审均未进行。

## 九、下一精确主攻问题

**P1-PHYSICAL-SIGNED-POWER-SOURCE-NORM**：在 R2 的实际真空中心商核，或 R3 已支付帽价格的共同正测度上，
证明足以覆盖完整物理源空间的有符号幂损失/有限物理矩阵范数，且在固定正物理时间与所需空间尺度上对格距一致。

验收可以走三种相容入口：真实电中心有符号幂加中性补空间估计；
R1/R4 完整物理矩阵的有理数谱证书；并行开放桥的真实 pinned 低谱范数。
每条都必须交付原始归一化下 q<1 的一致余量，不能由局部角度平均、裸环衰减、辅助提升奇偶或移动很多链接替代。

即使这个有限物理几何目标被支付，空间延伸、完整重整化场源覆盖、物理谱匹配和连续极限仍须单独证明。
当前没有完成杨–米尔斯质量间隙问题。
