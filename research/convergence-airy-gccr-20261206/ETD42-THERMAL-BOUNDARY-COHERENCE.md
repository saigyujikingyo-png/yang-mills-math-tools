# ETD42｜热尺度边界荷之后：相干带宽、实际双面元证书与红外真空对齐

2026-12-09。从实时研究头 `e1a424c19cc205fcf4473c560eec08178b52f046`
继续 ETD39；研究过程中接入并保留 ETD40-PKR 的
`379d88ab860c9cfe90062f938a9e54e7a975316b` 及其导航
`877e75fc55ec065c50e950229a10b1e5d89cb77b`，随后接入 ETD40-BDR
`d40e0478e61623c76158b1da538c68f610002103`。

冻结前第三次并发到达 ETD41-BCV 证明
`b240c08e5058f83be01b110d23629f8db59e35bf` 及导航
`aa3c6a90c331fc85ab675ece0ff6a176d6e5e7ea`。本轮公共名字据此为
**ETD42-TBC**；已经冻结的程序与子链保留其原 ETD41 工作标签，不冒充
重新执行或修改旧哈希。

最终又接入 **ETD40-CBDV** 证明
`8da5f3ff505dde4059d4eb5ff61f67d6458363e4` 与导航
`f2aac2d35c8a8aa83866f0b9de1314da3a84b994`。完整读取其主报告和相关荷相干、
连通区域准备、局域精度证明后，本轮再次下调新增计数，全部并行记录保留。

**本轮最实质的正向结果，是在两个共享原始边的连续 SU(2) Wilson
磁面元上，构造含相对 holonomy 的联合真空，并完成三组覆盖全部物理模式和
无限表示尾部的整数区间谱验收。** 同时，实际原模型的相位反例和增长平面图
的完整谱分析说明：保留热尺度荷、甚至得到接近 1 的 Rayleigh 比，都不能
单独验收联合真空消元。

全部解析推导为 **PROVED-DRAFT**。依赖 ETD39 完整低谱占有的原环面结论
明确保留 **CONDITIONAL** 状态；三组有限图接受算术为
**EXACT-FINITE-CERTIFICATE**，其解析归约仍须独立审计。连续极限质量间隙
保持 **OPEN**。

完整证明、程序、输入、有理数结果、日志、审阅和哈希见
[本轮包](etd42-thermal-boundary-coherence-20261209/README.md)。

## 1. 与另一侧的衔接和去重

[ETD40-PKR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/379d88ab860c9cfe90062f938a9e54e7a975316b/research/convergence-airy-gccr-20261206/ETD40-POSITIVE-KERNEL-RELATIVE-FRAME.md)
已提供真实原生正核残差、全部中心扇区惯性以及相对 Gram 逆矩接口。
这些接口及其尚未支付的热预算、源误差、相位损失全部保留。

随后到达的
[ETD40-BDR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d40e0478e61623c76158b1da538c68f610002103/research/convergence-airy-gccr-20261206/ETD40-BDR-JOINT-BOUNDARY-RANK-DRESSED-TRIAL.md)
证明了两切面联合轨道的更强必要原始 Schmidt 秩，并已构造共享面元的
相干坐标真空。我们全文读取并对其 R2 作了单独内部核查：树叶 Haar 积分
只用于辅助部分规范轨道，没有被偷换成 Wilson 场独立性。

因此，本轮 BC1、BC2 的载荷/秩链和 BD1 的相干冷试探链保留为复核与细化，
**严格新增计数均置零**。直接在 G 空间给出的闭式试探、单点
`rank=o(beta^(3/5))` 细化仍可使用，但不借此重复计算研究循环。

随后 [ETD41-BCV](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b240c08e5058f83be01b110d23629f8db59e35bf/research/convergence-airy-gccr-20261206/ETD41-BOUNDARY-COHERENCE-SIGNED-SOURCES.md)
也独立得到中心相位反例和完整奇偶退相干界，故本侧 BC3/BC4 一并置零。
它的全相邻耦合薄条和实际手征源条件方差结果完整接入：薄条具有正横向
尺度，而手征源界尚未覆盖全物理源或固定物理时间，这些限制均保留。

最后到达的
[ETD40-CBDV](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8da5f3ff505dde4059d4eb5ff61f67d6458363e4/research/convergence-airy-gccr-20261206/ETD40-COHERENT-BOUNDARY-DRESSED-VACUUM.md)
给出更强的原始荷块反集中界、同一连通平面 Wilson 区域的完整准备乘积与
直径阶修复，以及局域 Gaussian 精度的范围障碍。BW1、IR1、IR3、IR4 因而
再撤销新增计数。它的小曲率但严格正交试探作为共享失败条件保留；其
`sup_L limsup_beta` 的 `<0.13` 准备界也原样保留，不交换极限。

最终 16 个已记录的障碍—原始证明—回攻单元中，严格保留 **7 个新增**：
BW2–BW4、BD2–BD3、IR2、IR5。继承的 20 次配额尚缺 **13 次**。
IR2 只计实际二维平面的一步 Rayleigh/重叠双指数及明确的消元失败，
不再把一般的 Rayleigh 与 fidelity 分离作为新发现。
数值参数、检查、重放、审阅、接入和发布均不增加计数。详见
[中央去重账本](etd42-thermal-boundary-coherence-20261209/EVENT-LEDGER.json)。

## 2. 新的正向验收：实际共享双面元的全部物理谱

### 2.1 模型和完整物理空间

取三条根路径长度为 3、3、1 的 theta 图，即两个四边形共享一条原始链接。
保留七条原始空间链接、两个原始磁面元、普通 Wilson 动能和所有 Gauss
约束。树规范后以 U、V 两个 holonomy 表示，物理空间为

\[
L^2(SU(2)^2)^{\text{同时共轭}}.
\]

这里完整保留 U、V 的相对转轴自由度。不能用两个类函数空间的张量积
代替这一空间。三维空间环面的绕行电通量扇区在此有限填充图中不存在。

记

\[
A=MKM,\qquad G=K^{1/2}M^2K^{1/2},\qquad
M=e^{-\beta(2-\Re U-\Re V)/2}.
\]

A 和 G 具有相同非零谱，但其波函数以及荷、曲率乘法的表示不同。
所有计算都明确指定所在空间。

### 2.2 可写出的联合试探

本轮给出直接在动能 Gram 空间使用的正试探

\[
w_\beta(U,V)=
\exp\{-\beta\tau(2-\Re U-\Re V)
       -\beta\upsilon[1-\Re(UV^{-1})]\},
\]

\[
\tau=\frac2{\sqrt{45}},\qquad
\upsilon=\frac12\left(\frac2{\sqrt{21}}-\frac2{\sqrt{45}}\right)>0.
\]

相对 holonomy 是实际六边外圈。该因子位于试探态，未增加模型的磁作用。
两个正常模式的实际 G 精度为

\[
\gamma_\mu=\frac2{\sqrt{\mu(\mu+4)}},\qquad \mu=3,5.
\]

它们与 A 空间的精度不同。由既有完整固定图冷算子极限及本轮试探的
真实 Haar L² 收敛，归一化向量 v_beta 满足

\[
|\langle v_\beta,\Omega_{G,\beta}\rangle|^2\to1,
\qquad \frac{\langle v_\beta,Gv_\beta\rangle}{\lambda_0(G)}\to1,
\]

\[
\frac{\|P_{v_\beta^\perp}GP_{v_\beta^\perp}\|}
{\langle v_\beta,Gv_\beta\rangle}
\longrightarrow \left(\frac{5-\sqrt{21}}2\right)^2.
\]

这是固定图的构造结论；与并行 BDR 相干试探的核心机制重合，严格计数为零。
它没有给出增长图的统一冷极限误差。

### 2.3 有限 beta 的完整表示和严格证书

新实现使用完整基

\[
\psi_{n,m,j}=f_{n,j}(x)f_{m,j}(y)\sqrt{2j+1}P_j(z),
\qquad 0\le j\le\min(n,m),
\]

其中 x、y 是两个标量部，z 是相对转轴内积。原始共享边 Casimir 的
三对角矩阵由连续群微分推导，并与独立精确 6j recoupling 核对。磁矩阵元
是完整连续 Haar 积分，没有把截断后的基本乘法矩阵指数化来替代实际压缩。

取 P_R 为 n,m<=R 的完整子空间，B=MK^(1/2)P_R，
G_R=B*B，A_R=BB*。正截断满足

\[
0\le A-A_R,\qquad \|A-A_R\|\le\kappa_R=c_{R+1}(\beta)^3.
\]

对明确给出的有理数种子 w，定义

\[
m_j=\langle w,G_R^jw\rangle,\quad
\mu=\frac{m_2}{m_1},\quad
D=\operatorname{Tr}G_R^2-2\frac{m_3}{m_1}+\mu^2.
\]

真实完整空间向量 u=Bw/sqrt(m1) 已归一化。D 正好是其有限秩消元余项
的 Hilbert–Schmidt 范数平方，因此

\[
\boxed{\frac{\lambda_1(A)}{\lambda_0(A)}
\le\frac{\sqrt D+\kappa_R}{\mu}.}
\]

程序对 Bessel、磁指数、连续矩阵元及平方根全部使用向外有理数区间。
种子是显式正外圈试探的有理数表示提议；其正确性不依赖浮点特征向量。

| beta | R | 保留物理维数 | 支付全部表示尾部后的上界 |
|---:|---:|---:|---:|
| 4 | 6 | 140 | 0.062762388 |
| 8 | 8 | 285 | 0.059440290 |
| 16 | 12 | 819 | 0.058242877 |

小数均向上取整；程序实际比较精确有理数与 1/10。三组都严格接受。
这比仅报告一个有限矩阵的浮点第二特征值多支付了完整 Haar、算术与无限尾。
完整证明见
[BD 报告](etd42-thermal-boundary-coherence-20261209/boundary_dressed/REPORT.md)。

## 3. 在原始完整 Wilson 空间中：两侧边缘态正确仍可能相位完全错误

本节核心与刚到达的 BCV-IR1/IR2 重合，计零新增。保留独立推导及“两侧
完整边缘态保持”和真正有质量 Gaussian 的细化作为共享回归检验。

沿用 ETD39 未钉扎、无扭转的实际空间环面及完整 G 低谱窗口 F_theta。
取一个跨界切换顶点 x，令 U_x 为只作用于左侧原始链接的中心旋转 -I。
它保存 Gauss 物理空间、所有电中心扇区、全部联合边界荷概率以及两侧
**完整**约化密度矩阵；在相应跨界面元上却有

\[
U_x W_p U_x=-W_p.
\]

ETD39 的全窗口小曲率输入给出

\[
\|F_\eta U_xF_\theta\|
\le \sqrt{\frac C{\theta\beta}}+\sqrt{\frac C{\eta\beta}}.
\]

因此真实 G 真空经该相位翻转后，其实际 Rayleigh 比满足

\[
r_x=\frac{\langle U_x\psi_0,G U_x\psi_0\rangle}{\lambda_0}
\le 2\sqrt{\frac{2C}{\beta}}+\frac{2C}{\beta}\to0.
\]

这个反例保留正确荷分布、载荷、内部条件态及双方完整边缘态。失败发生在
跨荷扇区的相对相位，故单独匹配两侧局部数据不能验收联合真空。

进一步，在 s 个有原始独占见证面元的切换点上，将所有荷标签保留而只
删除奇偶相干，所得正算子 D_s(G) 满足

\[
\boxed{2^{-s}\le\frac{\|D_s(G)\|}{\lambda_0}
\le 2^{-s}+3(C/\beta)^{1/3}.}
\]

这控制整个奇偶块的最优谱值，不限于对某个真空向量取期望。全窗口结论
继承 ETD39/SD5 的反射正性与占有草稿；真空重叠的较弱版本可使用无 RP
的平均曲率输入。详见
[BC3](etd42-thermal-boundary-coherence-20261209/boundary_coherence/BC3-SAME-MARGINAL-WRONG-PHASE.md)
和 [BC4](etd42-thermal-boundary-coherence-20261209/boundary_coherence/BC4-PARITY-PINCHING-LOSS.md)。

并行 CBDV-R2 给出更强的回归检验：在其实际真空曲率输入下，可以通过缓慢
变化的荷相位构造与真空严格正交、两侧完整边缘态相同、每个原始空间面元
亏损仍为 O(1/beta) 的物理向量。这个结果归属 CBDV；本侧只读取主报告中的
陈述，不声称完成该可数多边形构造的独立全文审计。它未证明该向量处于固定
物理能量窗，却足以禁止用“小曲率加正确边缘态”代替真空方向验收。

## 4. 边界荷的热尺度还意味着相干矩阵元的热尺度

令 N 为一个实际切换点的 doubled-spin 荷标签。原推导结合 ETD39 的任意
有限表示集合不确定性与 ETD36 的实际高荷尾，证明过窄正相干带的失败。
晚到 CBDV-BA3 已给出更强且对荷区间位置一致的压缩界。直接接入后，对
由正相位平均实现、Fourier 支持 |m-n|<w 的完整算子，有

\[
\frac{\|\mathcal D_w(G)\|}{\lambda_0(G)}
\le \min\left\{1,9\left(\frac{C_*w^2}{2\beta}\right)^{1/3}\right\}.
\]

因此 w=o(sqrt(beta)) 时完整范数趋零，即使保留无限荷标签及全部重数。
这是 CBDV-BA3 与本侧分块范数步骤的直接推论，BW1 最终计零；全窗口前提
仍保留。以下正向上界及其实际谱费用是本侧保留的新返回。

有一个明确的正向近似。取

\[
j_w(t)=\frac{|\sum_{k=0}^{w-1}e^{ikt}|^4}{(2w^3+w)/3},
\qquad
\mathcal J_w(G)=\int_{-\pi}^{\pi}
j_w(t)e^{itN}Ge^{-itN}\frac{dt}{2\pi}.
\]

它是正算子平均，精确保留 |m-n|<=2w-2 的相干带，仍保留无限荷标签和
全部内部重数。利用真实动能倾斜证明的二、四阶算子矩与有界双对易子，

\[
\boxed{\frac{\|G-\mathcal J_w(G)\|}{\lambda_0}
\le C_J\frac\beta{w^2}.}
\]

上界不使用 ETD39 的 RP 假设。这里“正”指 Hilbert 空间上的半正定性，
不声称新坐标核逐点非负，也不声称建立新的 Wilson 抽样测度。

该费用在实际连续模型中确实存在。对真实四链接磁面元，先取
w/sqrt(beta)->c，再令 c 增长，有

\[
1-\frac{\lambda_0(\mathcal J_wG)}{\lambda_0(G)}
\longrightarrow \frac{C_0}{c^2}+O(c^{-3}),
\qquad C_0=0.233880259684625\ldots>0.
\]

归一化后的第二谱比也有严格正的 c^(-2) 改变，所以该误差不能全部通过
重新除以 Perron 根消去。证明还在完整 rooted 角动量空间上建立磁矩阵
逐项比较，并保留实际相关树桥/Gauss 通道，得到连通 M 面元 cactus 的
相干带 Perron 比恰为局部比的乘积。后续 M,c 极限为

\[
\log\frac{\|\mathcal J_w^{\otimes M}(G_M)\|}{\lambda_0(G_M)}
=-C_0\frac M{c^2}+O(M/c^3).
\]

因此固定总误差的带宽成本可达到 sqrt(beta M) 量级。它验证一种具体近似
的集体费用；不把 cactus 宣称为四维格的独立化，也没有给出任意试探算法的
普遍复杂度下界。原环面多点上界只使用收缩映射的望远镜求和，仍保留实际
关联。详见 [BW1–BW4](etd42-thermal-boundary-coherence-20261209/root/README.md)。

## 5. 红外检验：好的 Rayleigh 分母仍可配上错误的消元方向

取填满全部磁面元的 L×L 平面 Wilson 图，使用真实试探

\[
v_{\beta,N}=A_\beta^NM_\beta/\|A_\beta^NM_\beta\|.
\]

它保留全部空间耦合与表示。对每个固定 L,N 先取 beta->infinity，设完整
冷谱模式比为 r_jk。真实准备态的精确重叠与 Rayleigh 比为

\[
O_{L,N}=\prod_{j,k}(1-r_{jk}^{4N+2})^{3/2},\qquad
R_{L,N}=\prod_{j,k}\left(
\frac{1-r_{jk}^{4N+2}}{1-r_{jk}^{4N+4}}\right)^{3/2}.
\]

所有行列式归一化已保留。在 1<<N<<L 时，令 C_*=3zeta(3)/(64pi)，

\[
-\log O_{L,N}\sim C_*L^2/N^2,
\qquad -\log R_{L,N}\sim C_*L^2/N^3.
\]

取 N=floor(L^alpha)，2/3<alpha<1，则 R->1 而 O->0。更明确地，完整
物理消元比满足

\[
\frac{\|P_{v_N^\perp}T_LP_{v_N^\perp}\|}
{\lambda_0R_{L,N}}
\ge\frac{1-O_{L,N}}{R_{L,N}}>1
\]

最终成立。证明比较了不同渐近速度，没有把“小重叠”直接等同证书失败。
这排除了“先恢复全部磁耦合，再只检查 Rayleigh 分母”的修复策略。

两侧也给出具体修复。真实传播深度 N=2(L+1) 可得完整物理消元比
不超过 1-1/(L+1)；这一直接传播机制与 CBDV-DV2 重合，IR3 计零。
本侧保留的新构造以正移位预解算子近似精度平方根：

\[
\widetilde W=\frac h\pi\sum_{n=n_-}^{n_+}
e^{hn}(C+4I)[C(C+4I)+e^{2hn}I]^{-1}.
\]

选择相对标量精度 1/[8L sqrt(L+1)]，支付所有模式的联合误差后，同样得到
1-1/(L+1) 的完整消元上界。只需 O(log²L) 次移位求解，但每次都是
整个连通空间上的全局求解；不是固定深度局域电路或总运行时间估计。

有界紫外幅度的有限范围多项式精度在次数 o(sqrt L) 时无法保留真空重叠，
固定次数甚至使 Rayleigh 比指数衰减。其主要机制与 CBDV-IG3 重合，IR4
保留定量补充但计零；精确 slab 乘积 IR1 也与 CBDV-DV2 重合计零。完整证明
与实际反例范围见
[IR 报告](etd42-thermal-boundary-coherence-20261209/infrared_dynamics/REPORT.md)。

这些结论严格使用“先固定图取冷极限，再增长图”的顺序。未证明
beta~log(1/a) 的联合极限，得到的 1/L 长波尺度也没有成为非零物理质量。

## 6. 必须保留的对照与未付动力学

相位翻转、相干带近似和平方根精度在 U(1) 或 Maxwell 对照中也有对应
机制。BC3 还给出真实二模有质量压缩 Gaussian：完整 gap 恒为 1，固定
时间非真空范数恒小于 1，但保持双方边缘态的错误相位 Rayleigh 值可以
趋零。因此不能把这些局部或表示障碍反推为 Yang–Mills 不存在质量。

本轮的实际进展是给出可验收的有限联合真空，并把“试探是否正确”的条件
细化为三个不同问题：表示/载荷够不够、跨界相位对不对、完整非真空余项
能否在物理尺度收缩。前两者的成功不能代替第三者。

下一主攻仍是 **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**，现在与
PKR 的真实正残差和有符号相对框架并列对接：在原始三维空间环面恢复全部
跨块磁作用、荷重数及电中心扇区，对完整物理传播在固定正物理时间证明
细化和空间尺度一致的非真空收缩。不能把未知全局混合放进所谓局部输入。
具体下一步与失败条件见
[OPEN-INPUTS](etd42-thermal-boundary-coherence-20261209/OPEN-INPUTS.md)。

## 7. 实际验证与审计状态

三组 theta 证书全部以原样程序在新目录重放，精确输出逐字节一致。
有限基底的精确核验包括 140 项独立 Haar 径向积分、140 项 Casimir
多项式恒等式、49 个特征多项式及 49 个独立 6j 块。浮点基线最大物理
维数 70,210；加密复算最大 102,510。这些维数不代表四维 Gibbs 样本。

其他验证涵盖精确相位/边缘保持、原始空间面元几何、Jackson 系数与双对易
恒等式、完整冷模式和预解算子误差对照。各类别的准确计数、程序和限制在
[CHECK-RECORD](etd42-thermal-boundary-coherence-20261209/CHECK-RECORD.md)
逐项分开，不把所有断言合成“证明了多少定理”。

内部交叉审阅纠正了一处截断诊断的上界标签，并补足尾部；另将复数右边缘
的矩阵约定改为实际 ket 基下的约定。正文主要定理不受影响，旧记录与修正
原因都保留。新代码重新冻结重放，不用旧哈希冒充新版本。

本轮没有外部不同模型审计、Lean 核验、完整四维 Wilson Gibbs 抽样或目标
四维物理谱认证。三实验室公开目录与范围已刷新，未声称完成其全部原始长
证明审计。**严格新增 7/20，真实缺额 13；物理质量间隙仍 OPEN。**
