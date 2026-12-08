# ETD28 — 轨道检测器、全局 holonomy 障碍与连续非阿贝尔交换子通道

2026-12-08. 从活跃分支实际 HEAD
`09a6e00cb4e0a00bf80f17fb86662e703b468a88`（ETD27）进入。

发布前发现并保留并行提交 `81ca4851a5bf88ea1d340314e6699fdade6c9683`。
其[实际奇条件转移与奇偶受挫草稿](ETD28-CONDITIONAL-ODD-PARITY-FRUSTRATION.md)
与本文件使用不同的稳定文件名；本包在该提交之后增补，不覆盖其内容。

**本轮推进了检测器审计与实际连续群积分的数学接口；真实各向同性
Wilson 测度上的非微扰有符号抵消仍未证明。** 新的局部估计、有限几何
命题和明确参考积分为 **PROVED-DRAFT**；有限精确检查和浮点诊断分别记录。
三个同模型子代理参与了分工与交叉核对，不等同于外部模型、独立同行或 Lean 复核。

完整附件入口：[ETD28 研究包](etd28-signed-quotient-20261208/README.md)。
本轮记录五个有实际文献回攻的 ETD 循环；没有声称完成此前二十轮目标。

## 1. 冻结目标与原始测度

沿用 ETD26/27：四维有限周期纯 SU(2) Wilson，原始修正面元
`W_p=(-1)^{t(h)_p} ReTr(U_p)/2`，目标 `m=t23`、`s=(-1)^m`；其他标签 k
与其原始共同权重、满足各变换条件的源全部保留。X 为 direction-2 wrap
链接，纵向 t=x3；Y 为 direction-3 wrap 链接，纵向 x2。M=N0 N1。
私有带内部全部连续变量积分，保留端点及完整真实外部，所有涉及原始 Wilson 模型的平均都按
ETD27 指定的原始或实际偶化测度。

不把辅助群卷积步数当物理时间，不从 beta 的对数路径推导 RG，不将固定格
高 beta 控制交换成连续极限。目标仍是适当大固定物理尺寸上的一致偏差控制，
之后还须空间延伸、全部所需物理源与谱匹配、指定连续真空。

## 2. 首要检测器问题：表面被切断，但闭环观测仍在

### 2.1 保留原始面元无法再组成目标 23 二环面

只要完整 X 横截面上有一个内部 slice 被擦除，取二上链

\[
\omega_{23}(p)=\mathbf1\{p=(x;2,3),\ x_2=N_2-1,\ x_3=t_0\}.
\]

它是闭上链，与基本 23 二环面的配对为一；其每张支撑面元均碰到已擦除
链接。因此它在所有保留面元链上恒为零，任何保留闭二链都不能带非零 23
同调分量。允许沿 02、12 或其他方向绕行也无法改变这个结论。

仅擦除 X 且仍有完整纵向 slice 保留时，

\[
\operatorname{im}[H_2(K;\mathbb F_2)\to H_2(T^4;\mathbb F_2)]
=\operatorname{span}\{01,02,03,12,13\}.
\]

这里说的是环境同调像为五维，不是 K 的整个 H2 为五维。
证明及四个四维格的精确消元见
[ERASURE-TOPOLOGY](etd28-signed-quotient-20261208/ERASURE-TOPOLOGY.md)。

### 2.2 一个非线性、规范不变的绕环检测器仍可保留

在未擦除的 slice 上选同基点的绕行环路 P2、P3，定义

\[
C=\tfrac12\operatorname{ReTr}(P_2P_3P_2^{-1}P_3^{-1}).
\]

T_i 只会给各绕环乘中心符号，这些符号在交换子中抵消。故 C 属于 ETD27
保留的轨道不变量。在**全部修正面元严格等于 I**时，逐面平行输运相乘给出
`C=(-1)^m`。所以不能从面元二环面的缺失推出一切拓扑观测已经消失。

但这仍不是实际 Wilson 概率定理：严格平坦构型是一个特殊集合，尚未得到
`Pr(sign C != s)` 或最优统计检测误差的一致界。原始 SO(3) twist 文献也必须
区分闭平面 lift 不变量与有 monopole 的有限格场，不能直接导入完美分类。
见 de Forcrand–Jahn，<https://arxiv.org/pdf/hep-lat/0211004>，式 (16)–(20)。

### 2.3 相同保留轨道支持两种任意小局部曲率的延拓

在每条宽 w_i 的 X 带中让同一个 SU(2) 大圆按二进制选择 epsilon_i 旋转
零或 pi；带外上侧链接随之乘中心符号，并取 m=sum epsilon_i mod 2。
其保留数据恰为 `prod T_i^{epsilon_i} z0`，所以完整轨道观测相同。
全部非平凡面元满足

\[
1-W_p=1-\cos(\pi/w_i)=O(w_i^{-2}),
\quad
\mathcal D=M\sum_i\epsilon_i w_i[1-\cos(\pi/w_i)].
\]

其中 P3=I，故 C 恒为一，即使 m 为奇数。**严格平坦的检测器关系不能通过
“所有局部缺陷都小”直接延伸到 ETD27 的带宽。** w 取 beta log M 的尺度时，
该缺陷远小于既有 log(beta)/beta 尺度，旧局部尾界不能填补它。

同时，真实作用成本 beta D 仍可很大。这证明的是确定性小曲率推断失败，
没有证明两类延拓有相近积分质量，更没有证明最佳统计检测器消失。

## 3. 经典作用控制：单带势垒精确化，完整双接缝体现非阿贝尔差异

在恒等外部输运和两端点 I、-I 下，单带最小缺陷精确为

\[
\boxed{\inf\mathcal D_{+-}=Mw[1-\cos(\pi/w)].}
\]

将每列路径反周期延拓为长度 2w，离散 Laplacian 的第一奇 Fourier 模给出
下界；各列相同的大圆匀速路径达到它。相应作用成本约为
`pi^2 beta M/(2w)`。这是经典变分值，不是不断增长维数下的积分核对数比。

若同时释放完整 X、Y 接缝、冻结其他链接为 I，则 SU(2) 的 m=1 可取
`X=i,Y=j`，交换子为 -I，全部修正面元仍为 I。m=0 取 X=Y=I 也为零缺陷。
这个 twist-eater 控制已在 ETD25 中出现，本轮不将它冒充新结果。

新的同几何 Abelian 精确对照为：令 L=N2+N3-1，U(1) twisted 类满足

\[
\boxed{\inf\mathcal D^{U(1)}_1=ML[1-\cos(\pi/L)]>0.}
\]

原因是 L 个修正接缝面元的乘积必须为 -1，反周期 Fourier 下界再次适用，
均匀分配角度达到它。详见
[TOPOLOGY-AUDIT](etd28-signed-quotient-20261208/TOPOLOGY-AUDIT.md)。

这说明完整非阿贝尔集体变化具有局部单带变化没有的经典自由度；但相同
经典最低作用绝不等于相同 Haar 积分权重。

## 4. 新反例：树规范与星 Haar 积分之后，交换图仍可锁定

取三份严格平坦场：第一、第三份全部 I；第二份仅 direction-0 wrap 链接
全部为 P=i。选择不包含 wrap 边的共同 spanning tree，三者已处于同一树规范。
环面 holonomy 的半迹分别为一与零，残余根共轭不能消除其差异。

在一个合法 checkerboard 私有 X 链接上，原来两份场的**全部六个 staple
都恰为 I**，因此 D1=D2=0。只交换其中一条保留 direction-0 wrap 链接，
对应的两个混合星分别变成 `(5I,P)`、`(5I,P^-1)`。于是

\[
D_{\rm hybrid}=5,\quad h_{\rm hybrid}=\sqrt{26}\,\beta,
\quad
\psi_{\rm hybrid}=\log F_0(6\beta)-\log F_0(\sqrt{26}\beta).
\]

\[
\psi_{\rm hybrid}=(6-\sqrt{26})\beta
-\tfrac32\log(6/\sqrt{26})+o(1).
\]

实际积分星因子的三副本 minimum split 因而有

\[
P(\text{inactive}\mid\text{这些外部副本})
\le e^{-2\psi_{\rm hybrid}}\to0.
\]

这比 ETD27 的原始链接规范坐标反例更进一步：**每份场的实际 Gram 失配为零，
也不能保证交换所需的混合构型失配小。** 它是有限条件反例，没有证明这些
外部在物理细化中的出现概率，也没有推出完整积分图远距连通概率趋一。
它可嵌入 U(1)，所以仍不能当禁闭特征。

完整有向面元核验见
[TORON-HYBRID](etd28-signed-quotient-20261208/TORON-HYBRID.md)。
交换簇文献提供恒等式与增广机制，不能替我们支付混合因子的真实作用成本：
<https://arxiv.org/pdf/1512.02491>；
严格 Z2 lattice-gauge switching 的对象是有规定边界的曲面，见
<https://arxiv.org/pdf/2502.19942>，Theorem 1.1 / Lemma 1.2。

## 5. 连续交换子的精确熵核，以及新的非阿贝尔收缩机制

### 5.1 一个交换子的类别熵偏置仍可趋一

对独立概率 Haar P,Q，令 c=Re[P,Q]，其相对于 dc 的密度为

\[
f_c(c)=1-\arccos(c)/\pi.
\]

加等先验标签 s 和共同权重 exp(t s c)，修正迹 x=s c 的后验为

\[
E[s\mid x]=\frac2\pi\arcsin x,
\qquad
\boxed{b_1(t)=\frac{\cosh t-I_0(t)}{\sinh t}
 =1-\sqrt{2/(\pi t)}+O(t^{-3/2}).}
\]

故零最低作用仍允许类别积分比约为 `(2 pi t)^(-1/2)`。这把 ETD25 的
两 holonomy 对照变成了显式正共同测度上的后验公式；它没有被宣称为完整
四维 Wilson 的精确积分。

### 5.2 两个独立交换子给尖锐的 1/3 界

令 `C2=[P1,Q1][P2,Q2]`，四个输入独立概率 Haar。经典 Frobenius
surface-word 字符矩给群 Haar 密度

\[
p_2(U)=\sum_{n\ge1}n^{-3}\chi_n(U)
=\frac{\theta(\pi-\theta)(2\pi-\theta)}{12\sin\theta}.
\]

theta 为 U 的 SU(2) 特征角。直接计算得到

\[
\boxed{\frac{p_2(U)-p_2(-U)}{p_2(U)+p_2(-U)}
=\frac{\pi-2\theta}{3\pi},\qquad |\cdot|\le1/3.}
\]

因此任意共同非负终端权重 W 都满足

\[
Z_m=\int W(U)p_2((-1)^mU)dU\quad\Longrightarrow\quad |b|\le1/3.
\]

2k 个独立交换子通过卷积进一步给 `|p_(2k)^-|<=3^-k p_(2k)^+`。
U(1) 的交换子恒等于 I，不具有这一通道。原始字符矩属于经典群论；本轮是
将其显式计算并接入共同权重的类别接口，不声称发现新的 Frobenius 定理。
来源：Magee–Puder <https://arxiv.org/pdf/1902.04873>，Theorem 1.1。

### 5.3 必须支付实际依赖与剩余相对作用

取 `(P2,Q2)=(Q1,P1)`，即使每一对各自仍是 Haar 产品分布，两个交换子的
乘积也恒为 I，权重 exp(t Re U) 下偏差为 tanh(t)。因此“出现两个交换子”
和“每对各自 Haar”都不够，不能将真实 Wilson 关联外部独立化。

若原模型的真实积分确实能写成

\[
Z_m=\int W_z(U)p_{2k}((-1)^mU)r_m(z,U)dU d\nu(z),
\quad |\log(r_0/r_1)|\le\Delta,
\]

则有严格条件性结论

\[
\boxed{|b|\le\tanh\!\left(\operatorname{arctanh}(3^{-k})+\Delta/2\right).}
\]

这个实际嵌入和 Delta 的物理尺度控制尚未建立；它是新候选入口，不取代
ETD27 的有符号 Gram 主门。完整证明、依赖反例及数值对照见
[COMMUTATOR-CHANNEL](etd28-signed-quotient-20261208/COMMUTATOR-CHANNEL.md)。

## 6. 对 ETD27 的两个可靠加强

对原六 staple 星，可将局部剩余响应的全构型界加强为

\[
\boxed{0\le R_e\le\min\{8,\tfrac45D_e\}.}
\]

4/5 是允许任意非负 beta、lambda 时的最优普适系数。另有精确恒等式

\[
D_e=6\sum_{i=1}^6(1-W_i)
-\tfrac12\left|\sum_i v_i-6u\right|^2,
\quad R_e\le\tfrac{24}{5}\sum_i(1-W_i).
\]

原稿对应系数分别为 8 与 80。这改进了确定性局部响应控制，不给跨带
连通性或插值域内的真实平均估计。

弱参考 Möbius 误差也可用最优界

\[
\left|\frac{d+\rho}{1+d\rho}-d\right|
\le\delta(\eta)=\frac{2\eta}{1+\sqrt{1-\eta^2}},\quad |\rho|\le\eta<1
\]

替换旧的 eta/(1-eta)，多带误差仍为 `sum delta(eta_i)`。
证明和 ETD27 三副本连通支撑消去的审查见
[ALGEBRA-AUDIT](etd28-signed-quotient-20261208/ALGEBRA-AUDIT.md)。

## 7. 实际多副本检验的归一化合同

ETD27 已有 `F=E[s|I]=s prod xi_i`，本轮不把它重复计为新定理。
在同一实际 I 外部下独立生成两份条件副本，可测

\[
Q_2=E[s_1s_2]=E F^2,
\quad |b|\le E|F|\le\sqrt{Q_2},\quad Q_2\le E|F|.
\]

但外部必须只按原 law 加权一次。直接缝合两个未归一化核会把外部质量
Z(z) 变成 Z(z)^2；本轮保留了该错误的精确有理反例。
此外，去除观测信息不改变 `E F=b`，所以“相对于有偏先验的信息丢失”不
等同于类别公平。具体条件复制 law 见
[REPLICA-LAW](etd28-signed-quotient-20261208/REPLICA-LAW.md)。

## 8. 本轮验证与后续主门

四个脚本由主代理重新执行，均 exit 0。完整 stdout、环境、脚本哈希、命令
见 [CHECK-RECORD](etd28-signed-quotient-20261208/CHECK-RECORD.md)。

| 检查 | 实际范围 |
|---|---|
| 精确 F2 | 四个四维格及四个穿孔对照；6,528 个立方体闭上链检查 |
| 原始面元几何 | 40,704 个面元；多带同轨道延拓、保留绕环与 toron 混合星 |
| 精确 Fraction | 84 个多带轨道案例；3,078 个 Möbius 案例及 38 个等号点；32 个三副本累积量案例 |
| 连续 Gram | 39,424 个确定参数案例，含退化、零耦合及尖锐序列 |
| 连续 Haar | 八个单交换子、六个双交换子求积对照；48 个字符矩；257 个带解析尾界的级数点 |

连续求积的最大绝对差：单交换子 `3.73e-13`，双交换子 `1.56e-15`。
这都是有限计算诊断，不是区间证书或 Gibbs 采样。没有独立重证 ETD11 概率尾界，
没有运行 Lean、外部 Fable/Neon、真实 Wilson 生产链或物理极限计算。

**继续主攻 `P1-SIGNED-QUOTIENT-HOLONOMY-RESPONSE`：** 在原 Wilson 轨道
不变量 law 下，控制 `E F` 或给出真实统计检测/条件重叠证据；同时支付完整
环面 holonomy 与交换所用全部混合因子。新的交换子通道只作为明确保留
依赖成本的候选结构，首要准入要求是原始变量实现与实际 r0/r1 控制。

本轮没有理由无条件放弃无符号路线，也没有理由宣称它可行：保留环路的
平坦检测关系存在，小曲率稳健性反例也存在，真实统计权重尚待证明。
P1、完整源/谱门 P2、连续极限门 P3 和物理质量间隙均保持 **OPEN**。

## 9. 与并行 ETD28 的实际奇通道接口

并行提交在规定源支持下把原 Wilson 条件链写成实际 Doob 核，并提出
`P1-ACTUAL-ODD-PARITY-FRUSTRATION`。对同一真实投影联合密度 q 及相对奇偶
相关 xi，令 T=q xi、Q=q、D=Q*Q、B=T*T；以 gamma 表示 D 的偶通道混合间隙，
delta_fr=1-int |B|。其抽象估计是

\[
\|T\|^2\le1-\gamma\delta_{\rm fr}/8,
\qquad |b|\le E_{\rm actual}\exp[-\sum_i\gamma_i\delta_{{\rm fr},i}/16].
\]

这里的偶通道间隙是所定义条件桥的辅助量，不是已证明的物理谱隙。
源若位于全部私有接缝外，所述条件分解适用；仅仅对中心翻转不变的任意
非局部源并不自动保持 Markov 分解，必须合并块或扩大状态并重新估计各量。
真实源律下的累积量占有率仍待证明。我们只读核对其数学接口，未取得并重跑
其会话附件中的脚本，因此不把该文报告的数值计数加入本包复算统计。

本包的尖锐参考误差可直接接入这一框架：若在**同一个实际 q_i** 下
`|xi_i-d_i|<=e_i`，可取 `e_i=delta(eta_i)`，则

\[
\|T_{\xi_i}-T_{d_i}\|\le e_i,
\qquad
|\delta_{\rm fr}(\xi_i)-\delta_{\rm fr}(d_i)|\le2e_i.
\]

第一式由条件 Jensen 和逐点支配，第二式由两个 xi 因子的乘积差及 D 的
归一化得到。不得把 q_i 换成弱参考测度。toron 反例则说明，证明
gamma_i 或路径奇偶分歧的物理尺度下界时，不能只检查各原副本的 D_e。
双交换子 1/3 界也没有自动实现这份实际 Doob 核。详见
[并行整合记录](etd28-signed-quotient-20261208/CONCURRENT-INTEGRATION.md)。

这次整合不计入五个 ETD 循环，也不将并行草稿升级为外部独立验证。
