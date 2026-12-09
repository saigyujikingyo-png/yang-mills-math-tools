# ETD38｜真实物理源下的 Gram 逆矩与八中心低能谱

**完整标识：ETD38-PHYSICAL-GRAM-QUARTIC-SPECTRUM。日期：2026-12-09。**

从实际读取的研究分支 `fec2cdf7` 继续，接入 `1bdbe96d` 的 ETD36-LER、
ETD37，随后接入 `da43e85e` 的 ETD38 与 `78e72c35` 的 PST20。
严格去重后保留 **21 个实质性 ETD 循环：GI 6 项 + SK 6 项 + OP 6 项 + NR 3 项**。
GI2 的完整物理源准入、SK1 的共边双面完整冷谱与晚到成果重合，计零；
原有 NR3 树形电荷拼接同样计零。新触发的 GI7、SK7、NR3-D 分别
支付奇异通量、实际中心定位和完整源的多体时间深度，不以检查或改写补数。
详细证明、触发记录、原始来源、程序与核验记录见
[完整计算包](etd38-physical-gram-quartic-spectrum-20261209/README.md)。

所有新解析结果均为 **PROVED-DRAFT**。同模型分工复核和程序检查
不等于外部独立审稿或形式化验证。**四维连续物理质量间隙仍为 OPEN。**

## 一、本轮真正推进了什么

这次有两条正向推进和两组必要的反向检验。

第一，四个连续 SU(2) holonomy 的联合弱轴分析，将 Gram 逆矩推进到
全部 p<3，首次支付这条局部链所缺的二阶逆矩。接上并行 ETD38 已支付的
完整物理源准入，可以去掉真实局部运输场的正则化，并证明实际 Perron
测度下的弱导数、散度和 Ward 恒等式：Gram 奇异集合没有额外边界通量。
所有源之间的干涉和实际归一化都保留；有限运输的累计测度代价仍需支付。

第二，在明确限定的三链接、三对易子 Wilson 小模型上，已经从单中心的
四次势近似推进到 **八个中心共同决定的完整低能谱极限**。这使共同
真空能量、中性激发与七个电中心扇区的分裂第一次在本条仓库证明链中
得到同一实际传递算子下的清楚区分。进一步给出七个电中心扇区
指数小分裂的显式上界。量子横向零点能机制是经典文献已有
内容；本轮所支付的是其与这个完整紧致 Wilson 算子的谱收敛关系。

反向检验则说明：经过物理 Gauss 投影的交换图仍可能在有谱隙时几乎
处处锁定；精确中心化也会改变最坏源 Gram 的衰减指数。这两件事要求
后续证明保留真正的有符号传播，并明确使用哪一种源和归一化。

| 对象 | 本轮得到的结果 | 不能据此推出的结论 |
| --- | --- | --- |
| 实际4D非共面私有链接 | 联合 Gram 小值尾及完整低能源逆矩 | 物理中心奇通道收缩 |
| 实际空间伴随连接 | 稠密锚点界、坏事件逆矩、统一平均 Green 函数 | 物理 Hamiltonian 的质量间隙 |
| 固定连通 Wilson 图 | 完整冷极限谱及明确空间软模 | 随格距与体积同步变化的一致谱界 |
| 三链接对易子 Wilson 小模型 | 八中心范数预解式极限、分扇区低谱及实际电分裂上界 | 四维实际格距下的中心隧穿率 |
| 完全积分的相干接缝条件核 | 全源与精确中心化源的锐渐近 | 相干外部构型在真实外部测度中的典型性 |
| 物理双副本交换核 | 不可消去的负三角、实际连通 Wilson 图锁定及全源深度界 | 交换连通率就是物理关联长度 |

## 二、GI1：四个 holonomy 的联合弱轴支付了二阶逆矩

在真实 time-2 空间切片上选取非共面的私有链接，并保留其全部六个
原始 Wilson 面元。冻结其余链接与规范积分变量后，运输回同一根点的
`q` 个 holonomy 是真正条件独立的 vMF 四元数，其局部场不超过 `6 beta`。
写 `U_i=(u_i^0,a_i)`，定义

\[
H_q=\sum_i(I-\operatorname{Ad}U_i)^T(I-\operatorname{Ad}U_i)
=4\sum_i(|a_i|^2I-a_i a_i^T),\qquad
\Lambda_q=\lambda_{\min}(H_q),\qquad C_\beta=32(1+6\beta).
\]

新的联合尾界是

\[
\Pr(\Lambda_q\le t\mid z)
\le\min\{1,q(C_\beta t)^{q-1}\},
\]

因而对 `0<p<q-1`，

\[
\boxed{\mathbb E[\Lambda_q^{-p}\mid z]
\le q^{p/(q-1)}C_\beta^p\frac{q-1}{q-1-p}.}
\]

特别是

\[
\boxed{\mathbb E[\Lambda_4^{-2}\mid z]
\le3\,4^{2/3}C_\beta^2.}
\]

关键并非再优化一对 holonomy 的常数。若联合矩阵有弱方向，取模长最大的
`a_j`，其余所有 `a_i` 必须同时靠近 `a_j` 的轴。把“j 最大”的条件从事件
中丢掉后，才对其余真实条件独立变量相乘，从而得到 `q-1` 个小值因子。
这种做法保留了旧“两对最小值相加”估计丢失的相对方向信息。

同一真实条件律还有阶数匹配的下界，因此有限 beta 下
`p>=q-1` 的逆矩发散；这不是任意松弛的充分范围。
[完整证明 GI1](etd38-physical-gram-quartic-spectrum-20261209/root/GI1-SHARED-AXIS-INVERSE.md)。

## 三、继承的完整物理源准入与本轮新逆矩的组合

记原始正物理传递算子为

\[
A=M P_G K M,\qquad \lambda_0=\|A\|,\qquad
P_\theta=\mathbf1_{[\theta\lambda_0,\lambda_0]}(A).
\]

设非负规范不变可观测量 `Phi` 在 **实际 A² 的中间层条件律** 下，对每对
端点均满足 `E_bridge Phi<=C`。那么

\[
\boxed{P_\theta M_\Phi P_\theta\preceq C\theta^{-2}P_\theta.}
\]

这个结论覆盖该谱子空间的每个线性组合，因此同时控制完整源 Gram。
它不是把若干单源估计并列起来，也没有在插入源后继续假装私有变量独立。

证明的两个步骤很短，但各有必要。实际中间层估计先给出逐点核不等式
`(A Phi A)(x,y)<=C A²(x,y)`。这 **不直接是 Loewner 序**；先对测试函数
取绝对值，得到 `||A Phi A||<=C lambda0²`，再仅在真实正谱窗口中使用
`A^-1`，才得到上式。无界 `Phi` 由单调截断处理。

对物理 Hamiltonian

\[
H_a=-a^{-1}\log(A/\lambda_0),\qquad E\le E_*,
\]

有 `theta=exp(-a E*)`，所以付费仅为 `exp(2aE*)`。于是 GI1 的二阶逆矩
可以在完整低能源空间上使用：

\[
\langle\psi,\Lambda_4^{-2}\psi\rangle
\le3\,4^{2/3}C_\beta^2e^{2aE_*}\|\psi\|^2.
\]

并行 TC2 已有带真实热迹因子的通用热对角包络；晚到 ETD38 SN3 还已
证明等价的实际 Perron 行准入。因此独立推导的 GI2 保留为继承证明，
**新增计数为零**。这里实际新增的是 GI1 的联合 p<3 范围及它对下游
奇异运输导数的支付；不声称任意可观测量都有端点一致的条件矩。
[完整证明 GI2](etd38-physical-gram-quartic-spectrum-20261209/root/GI2-PHYSICAL-BRIDGE-SOURCES.md)。

## 四、GI3–GI5：从一个锚点推进到真实空间平均响应

旧的单锚点方案在每个盒子只保留一处好位置，付出了可避免的盒体积损失。
实际条件律已经允许每盒保留正密度的好位置。通过场的模长、标量 Neumann
Poincare 不等式和全部锚点值，得到伴随连接 Laplacian `L_U` 的高概率下界

\[
\lambda_{\min}(L_U)
\ge\frac{c}{1+\beta+\log^{2/3}(V/\delta)}
\]

以及失败概率 `delta`，常数在证明中完全明示，并要求盒子在空间周期内放得下。
在 `beta` 与 `log V` 同阶的细化路径上，它把旧的 `log^-2 V` 尺度改善为
`log^-1 V` 尺度。插入完整物理低能源后，坏事件概率至多再乘
`exp(2aE*)`。

仅有高概率界还不够：坏构型可能主导逆矩。GI4 用真实四 holonomy 见证、
包含重复边遍历的原始路径估计，以及 GI1 的二阶逆矩，完整支付了坏事件的
逆响应贡献。这里没有删去稀有构型，也不需要它与见证独立。

对平均响应，可以进一步利用空间维数三。定义

\[
\mathcal G(U)=\frac1{3V}\operatorname{Tr}L_U^{-1}.
\]

GI5 证明，在明确的盒尺寸条件下，存在与 beta 和体积无关的有限常数 `C_*`，

\[
\boxed{\mathbb E_{\rm bridge}\mathcal G\le C_*,\qquad
P_\theta M_{\mathcal G}P_\theta\preceq C_*\theta^{-2}P_\theta.}
\]

证明逐项控制正随机游走展开中的正交运输矩阵，用三维标量热迹的
`t^-3/2` 衰减计算全部模态，而非用最小特征值代替每一项。Neumann 分盒只
用于被测的经典连接能量；真实 Wilson 测度中所有跨盒面元仍在。

这个常数非常保守，约为 `1.83e8`，其意义是有明确的尺度一致性，不是
可读作物理质量的数值。三维无质量标量 Gaussian 也有有限的对角 Green
积分，所以这个结果不能单独推出质量间隙。它为未来的规范协变运输支付了
一个此前没有的实际源加权几何输入。
[GI3](etd38-physical-gram-quartic-spectrum-20261209/root/GI3-DENSE-ANCHOR-SOURCE-GAP.md) ·
[GI4](etd38-physical-gram-quartic-spectrum-20261209/root/GI4-PAID-GLOBAL-INVERSE.md) ·
[GI5](etd38-physical-gram-quartic-spectrum-20261209/root/GI5-UNIFORM-ADJOINT-TRACE.md)。

## 五、严格低能窗口不能免费换成平均能量

GI6 给出一个实际连续 SU(2) 电 Wilson 图对照。四个未填充环在一个顶点相接，
所有原始时间面元、完整 Gauss 约束与实际对数传递 Hamiltonian 保留；此处
没有声称它就是四维有空间磁作用的目标格。

令 `x_i=Re U_i`，用中心偶多项式 `u_N` 正比于 `product_i x_i^(2N)` 构造
规范不变源。Bessel 正级数直接控制其真实 Wilson 能量，精确 Haar 矩给出
集中尺度。把它与真空以经过计算的幅度叠加后，可以保持

\[
\|\psi_N\|=1,\qquad
\langle\psi_N,H\psi_N\rangle\le E_*,
\]

同时对每个 `p>1/2` 都使 `E_|psi_N|² Lambda4^-p` 无界；对 `p<3`，每个
单独的期望仍然有限。特别是二阶逆矩可以趋于无穷。
再乘第五个未填充环上的中心偶角色 `chi_2`，源就与实际真空正交，而平均
能量只增加一个固定常数，逆矩结论不变。

因此“中心中性”“已经减去真空”“平均物理能量有界”这些条件本身仍不能
替代 GI2 的严格窗口。并行 TC6 的熵界保持有效，但其无界可观测量版本需要
实际热指数矩；不能将这个条件省略。
[GI6 完整构造](etd38-physical-gram-quartic-spectrum-20261209/root/GI6-MEAN-ENERGY-INVERSE-OBSTRUCTION.md)。

## 六、GI7：去掉 Gram 正则化，并排除隐藏的奇异通量

这是接入 ETD38 的短步运输后新触发的问题。令
\[
B=[I-\operatorname{Ad}A_1,\ldots,I-\operatorname{Ad}A_4],\qquad
G=BB^T,\quad w=\lambda_{\min}(G)^{-1},\quad b=\operatorname{Im}A_1.
\]
在四个原始私有链接上定义真实向量场
\[
v=B^TG^{-1}b.
\]
它几乎处处满足精确响应 `Bv=b`。问题是，单有“奇异集合概率为零”并不足以
把点态微分变成弱微分：积分分部可能遗留集中在该集合上的通量。

设 `V=B^TG^-1`、`Pi=VB`。稳定的伪逆微分公式是
\[
dv=(I-\Pi)(dB)^TG^{-1}b-V(dB)v+Vdb,
\]
从而十二个私有方向的系数导数满足
\[
|D_Tv|^2\le384w^2+6w.
\]
现在新支付的二阶逆矩恰好使其可积。更强地，对实际光滑场
`v_epsilon=B^T(G+epsilon I)^-1 b`、任意 `2<p<3` 及完整低能物理源 F，
\[
\int|D_Tv_\epsilon-D_Tv|^2|F|^2d\pi
\le1632\,e^{2aE_*}K_p\epsilon^{p-2}\|F\|_\pi^2,
\quad K_p=4^{p/3}C_\beta^p\frac3{3-p}.
\]
因此正则化在真实测度下按部分 Sobolev 范数收敛。直接奇异壳检验也给出
`epsilon^-2 Pr(lambda<=2epsilon)=O(epsilon)`，使潜在通量消失。

保留未知真空的真实 score 后，获得
\[
\boxed{\int\mathscr V f\,d\pi
=-\int f\,\operatorname{div}_\pi\mathscr V\,d\pi.}
\]
`D=V·nabla+(div_pi V)/2` 在光滑物理稠密域上为可闭的反对称算子。
这里只得到合法的无正则化局部响应；平方可积散度不保证全局流的 Jacobian
指数矩，也不保证本质反自伴性。它的散度源代价仍可达 `O(beta³)`。

利用继承 SN4 的阈值拆分，还可得到完整源的
`||V F||²=O(beta³ a^(3/5))`（取 `p=5/2`）。这个直接代入的改进计零；
GI7 新增的是弱导数、奇异通量和真实 Ward 极限的完整合法化。
[GI7 完整证明](etd38-physical-gram-quartic-spectrum-20261209/root/GI7-UNREGULARIZED-GRAM-WARD.md)。

## 七、固定连通图：完整冷谱已算清，空间软模也明确出现

SK1 的共边双面完整冷谱与并行 ETD38 SC5–SC6、PST20 T4–T5 重合，
新增计零，其一般固定图表述作为补充保留。它保留全部边、面元和物理 Gauss 投影。对满足唯一平坦点与
非退化磁 Hessian 条件的固定图，树规范后的实际算子在冷缩放下按
Hilbert–Schmidt 范数收敛到一个明确的离散 Gaussian 传递核，因此包括所有
增长表示标签的完整谱尾都已处理。

对两个共边正方形，循环协方差是

\[
C=\begin{pmatrix}4&1\\1&4\end{pmatrix}.
\]

其最慢参数为 `mu=3`，完整 SU(2) 物理第二特征值与 Perron 根之比满足

\[
\boxed{q_\theta(\beta)\longrightarrow
\left(\frac{5-\sqrt{21}}2\right)^2
=\frac{23-5\sqrt{21}}2\simeq0.0435607626104.}
\]

平方来自真正的残余 Gauss 约束：一次 Hermite 激发是向量，不是物理标量；
首个物理激发是二次标量。共享边产生的非零协方差没有被删除。

但 SK2 将几何扩展为保留全部相互作用的 `L×L` 平面方格后，得到最小
冷参数 `mu_min=8 sin²(pi/[2(L+1)])`，因而

\[
-\log q_{L,L}^{\rm cold}\sim\frac{2\sqrt2\pi}{L+1}.
\]

局部小图的强收缩不能逐面复制为大图的一致收缩。这是先固定图取冷极限、
再扩大图的顺序结论；没有交换为 `beta~log L` 的联合极限。
[SK1–SK2 完整证明](etd38-physical-gram-quartic-spectrum-20261209/spatial_kinetic/REPORT.md)。

## 八、主谱结果：实际三对易子模型的八中心极限

现在看一个空间三方向周期都为一的明确小模型：三个 SU(2) 链接，全部
三个对易子面元，以及同时共轭 Gauss 约束。它保留真正的非阿贝尔相互作用，
但几何范围不等于目标四维空间周期至少四的格。

其作用恰好是

\[
V(U)=2\sum_{i<j}|u_i\times u_j|^2.
\]

在每个中心附近取 `h=beta^-1/3`、`U_i=sigma_i exp(h x_i)`，出现

\[
H_q=-\frac12\Delta_{\mathbb R^9}
       +2\sum_{i<j}|x_i\times x_j|^2.
\]

经典势在共线向量上为零，但横向量子零点能给出

\[
H_q\ge-\frac14\Delta+\sqrt2\sum_i|x_i|.
\]

所以它有紧预解式及简单正基态。这个机制沿用 Simon 的经典论证；仅靠
局部势展开还不足以把结论带回实际 Wilson 算子。

### 8.1 本轮支付了此前缺失的全局逃逸与谱尾

SK5 在完整紧致群上证明球面横向不确定性，并利用真实 Bessel 乘子得到

\[
(-\Delta)K_\beta\preceq2\beta(I-K_\beta).
\]

它把真正 Wilson 算子的低损失源映到受紧致 Hamiltonian 控制的源。
对任意有界的重标度能量序列，用 `g=A f` 可以同时控制近似误差、所有八个
中心内的局部 `H¹` 范数，以及离开中心半径 `R h` 的 `O(1/R)` 质量。

SK6 再用完整的强生成元极限和正二次型对偶不等式，证明

\[
\boxed{\left\|(T_h+1)^{-1}
-\left(\bigoplus_{\sigma\in\{\pm1\}^3}H_q+1\right)^{-1}\right\|
\longrightarrow0,\qquad T_h=h^{-1}(I-\widetilde A_\beta).}
\]

这里使用精确八个半球坐标的等距识别。有限 `h` 的预解式本身并不紧，
其本质谱值 `h/(1+h)` 在证明中保留并趋零。这一点防止把局部近似误当成
完整谱定理。

### 8.2 中性激发和电中心分裂的首阶不同

令 `epsilon_j` 为 `H_q` 在同时 SO(3) 不变空间上的有序特征值。
对每个中心角色 `chi` 与每个固定谱序号 `j`，

\[
\boxed{\lambda_{\chi,j}(\beta)
=1-h\epsilon_j+o(h).}
\]

实际 Perron 根来自平凡角色，所有扇区都用它归一化。因此

\[
\boxed{
1-\frac{\lambda_{0,1}}{\lambda_0}
=h(\epsilon_1-\epsilon_0)+o(h),\qquad
1-\frac{\lambda_{\chi,0}}{\lambda_0}=o(h)\quad(\chi\ne0).
}
\]

这比只知道共同损失 `1-lambda0=Theta(beta^-1/3)` 更进一步。
共同真空损失在物理比值中抵消；中性激发留下四次 Hamiltonian 的谱差；
七个电中心扇区则在更小的阶上分裂。

若步数满足 `N_h h→t>0`，中性比值趋于
`exp[-t(epsilon1-epsilon0)]`，而七个电中心首模的比值趋于一。
因此局部非阿贝尔量子约束本身不能替代全部中心通道的物理收缩。
其精确中心隧穿渐近、增长空间图以及四维格距关系仍未证明；
下面的 SK7 进一步支付了一个非最优的实际上界。
[SK6 完整证明与范围](etd38-physical-gram-quartic-spectrum-20261209/spatial_kinetic/SK6-EIGHT-CENTER-SPECTRAL-LIMIT.md)。

### 8.3 SK7：在真实 Perron 测度下支付中心定位

令 `R(U)=sum_i |Im U_i|`。对实际非局域传递算子，新的全空间二次型障碍为
\[
I-A_\beta\succeq\frac{R}{9\sqrt2+6}
-\frac{3\sqrt2}{(9\sqrt2+6)\beta}I.
\]
结合精确 Perron 加权恒等式，以及原始连续 Wilson 增量的 Gamma 指数矩，
得到对固定中心邻域 `C_delta` 的真实定位界
\[
\int e^{2\alpha\sqrt\beta\,d(U,\mathcal C_\delta)}d\pi_\beta(U)\le2.
\]
磁作用和真空权重都没有替换为独立参考律。再在每个非平凡中心角色中
选择合法物理试探源，可得全部七个扇区统一满足
\[
\boxed{0<1-\frac{\lambda_{\chi,0}}{\lambda_0}
\le\frac{54\pi^2}{\beta}e^{-c\sqrt\beta}
+2^{15/2}e^{-\beta/256}.}
\]
这是显式但保守的**上界**。证明中的 `c≈0.00240366`，充分阈值约为
`beta0≈4.96×10^14`，因此不把它描述成中等耦合下的实用数值估计。
它定量证明了这个固定非阿贝尔小模型的电中心分裂比中性四次谱隙更小；
没有给出匹配下界或最优隧穿作用。
[SK7 完整证明与两份冷读复核](etd38-physical-gram-quartic-spectrum-20261209/spatial_kinetic/SK7-ACTUAL-CENTER-AGMON-BOUND.md)。

## 九、原始接缝连续积分后的全源与中性源

OP1 首先给出原始 Bingham 根条件分布的精确拒绝抽样，接受率有与场强无关的
下界 `2/(3 sqrt3 pi²)`，并给出保留全部类别标量的估计式。这是辅助条件
模拟器，不是完整 Wilson Gibbs 抽样，更不是物理谱隙。

在完整相干双接缝条件几何中，令 `t=beta N0 N1`，时间方向为二，选择真实
空间缠绕源 `x=Re Q`。保持 Q 不动的最优根翻转仍留下实际类别质量差。
对最高次数 `L` 的全部多项式源，其最差接受 Gram 为

\[
\rho_L(t)\sim c_L t^{-L-1/2},\qquad
c_L=\frac{\sqrt2(L!)^3}{\sqrt\pi(2L)!}.
\]

这个结果包括所有随 `t` 变化的源系数与干涉项。渐近最坏源是重标度的
Hermite 多项式；例如二次源要保留 `x²-1/(4t)`，不能只检查 `x²`。
OP3 给出了有限参数不等式，并使该渐近对 `L=o(t^(2/5))` 一致。

### 精确中性中心化改变指数

偶次数空间含常数。OP6 因此重新在实际共同条件 Gram 下要求
`D_t(f,1)=0`，对每个偶数 `L>=2` 得到

\[
\boxed{\rho_L^0(t)\sim
\frac{4(L-1)^3}{3L-4}\,c_{L-2}\,t^{-L+3/2}.}
\]

精确中心化消耗了两个次数，衰减指数改变，但最坏条件源的统一收缩仍会
消失。新的渐近对 `L=o(t^(1/5))` 一致，依然覆盖对数次数增长。
这里减去的是实际相干条件律的均值；它没有自动成为完整 Perron 真空正交。

OP4 还把该结论推进到保留全部原始面元的一个显式扰动邻域，付费为实际
作用变化的二次量。OP5 则证明：若连空间 Q 也运输，任何规范化类别耦合
对源 `Re Q` 的均方位移趋于 `1/2`，对中心中性源 `(Re Q)²` 趋于 `3/8`。
把归一化类别的形状匹配起来，不能同时免费保留这些空间源。

这些均是指定外部构型下的真实条件定理。外部构型的占有概率与实际开中心
传播范数未被这些公式估计。
[OP1–OP5](etd38-physical-gram-quartic-spectrum-20261209/orbit_physical/REPORT.md) ·
[OP6](etd38-physical-gram-quartic-spectrum-20261209/orbit_physical/OP6-CENTERED-NEUTRAL-GRAM.md)。

## 十、物理投影后的交换仍不等于物理传播

用真正物理 Perron–Doob 核 `P` 构造双副本反对称交换核，其标记由两种
端点接法的差给出。这是容纳完整中性谱的一种合法有界有符号通道。
若只要中性谱，必须先在每个单副本中做中性投影；只要求双副本总电荷中性，
仍会错误地留下两个带电模态的组合。

NR1 在实际4D物理核上证明存在无法通过局部重新定向消除的负三角：两个
独立 Wilson 环的核导数度量提供二维正平面，三个夹角120度的方向使三个
交换 minor 同时为负。磁作用与实际 Perron 因子从交比中精确抵消，但没有
从概率测度删除。这个符号机制在 U(1) 与有质量 Gaussian 对照中也存在，
所以它本身不是非阿贝尔禁闭的判据。

NR2 更进一步构造了一个完整、连通的连续 Wilson 图族：正方形面元通过
桥树连接，所有该图原有的作用与 Gauss 约束保留。在固定 beta 下，完整
物理谱满足与面元数 `M` 无关的收缩界，但几乎所有双副本交换行的无符号
保留率仍趋于一。真实、固定、非稀有的源加权 posterior Gram 也能出现
同样锁定。

所以，消除原始规范坐标伪差异是必要步骤，却仍不足以使交换连通图成为
物理关联长度。后续必须在完整有符号幂、真实源权和相位几何中控制损失。
本轮没有把这张特殊桥树图替换成含跨块磁面元的目标4D空间格。
[NR1–NR2 完整证明](etd38-physical-gram-quartic-spectrum-20261209/neutral_replica/REPORT.md)。

### 10.1 NR3-D：在实际连通 Wilson 图上支付整个源空间的时间深度

固定步数的锁定不意味着应永久放弃该充分判据。在上述填充方格桥树图上，
精确积分原始树链接后，完整物理 Doob 算子可写成
\[
P_M^n=(P_{\rm root}^{n})^{\otimes M}W^n,
\]
其中 W 是保留相对取向和共同 Gauss 约束的真实相关 Markov 后处理。
最终物理行并不独立。对两种匹配分布的二元散度使用数据处理，再以真实
单元核的双侧平滑支付 Perron 因子，得到完整输运源 Gram 的界
\[
0\preceq H_n\preceq j_nG,\qquad
j_n\le4M(e^{4\beta}-1)^2q_{\rm root}^{2n-4},
\]
在明确的单元行误差小于 `1/2` 条件下成立。它对所有源线性组合成立，
没有源维数因子。

并行 SC5 的完整根单元冷极限保证足够大但未数值认证的有限 beta 以后
`q_root<=1/4`。于是
\[
\boxed{n\ge\left\lceil5+\frac{\log M+8\beta}{\log4}\right\rceil
\quad\Longrightarrow\quad H_n\preceq4^{-n}G.}
\]
固定 beta 时，一条真实类函数本征源同时给出必要深度 `Omega(log M)`。
在这族图上，充分判据的体积锁定可以用有代价的对数深度解除。
真正目标格子的跨块磁性面元会破坏上述积分后的乘积—后处理分解；
这里没有把它们省略。PST20 的条件源方差提供另一条有符号损失接口，
应保留其独立贡献。
[NR3-D 完整证明](etd38-physical-gram-quartic-spectrum-20261209/neutral_replica/NR3-D-COMPLETE-SOURCE-DEPTH.md)。

## 十一、核验、计数与下一主攻缺口

五个原有程序与三个新增检查程序的冻结版本均由 root 在独立目录执行；
没有为重复计数而重跑原有五个程序。命令、退出码、脚本和结果散列
见 [REPLAY.json](etd38-physical-gram-quartic-spectrum-20261209/REPLAY.json)。
具体算例类型见 [CHECK-RECORD.md](etd38-physical-gram-quartic-spectrum-20261209/CHECK-RECORD.md)。
精确有理数恒等式、连续求积、70位高精度 Bessel 值及一般浮点谱诊断分开标注。
它们不替代无穷维解析证明，也不构成目标4D的区间谱证书。

最终严格计数为 **21**：GI1、GI3–GI7；SK2–SK7；OP1–OP6；
NR1、NR2、NR3-D。GI2、SK1 与并行成果重合，新增计零；旧 NR3 的
电荷融合仍计零。来源刷新、相同结果的独立重建、代码检查、同模型复核、
直接推论与仓库出版也计零。前轮 ETD35/SMA20 的缺额以及 PST20 的
14/20 记录均保持原状，不由本轮回填。
[完整事件账本](etd38-physical-gram-quartic-spectrum-20261209/EVENT-LEDGER.json)。

本轮新增的主攻接口是 **P1-ACTUAL-PHYSICAL-GRAM-SIGNED-COMPARISON**，
与现有真实热残差、边界电荷拼接、ETD38 的物理窗口局部运输、
PST20 的实际物理副本源方差及完整有符号源范数目标并行。
最终接入的 ETD39 还在明确继承草稿条件下排除了独立中性乘积试探态的
Rayleigh 分母方案；后续空间比较必须保留相关边界电荷及其真实权重。
下一项必须支付的数学输入是：把现在已准入完整物理低能源的非阿贝尔
几何估计，连接到实际有符号传播的定量损失，或者在真实跨块磁作用下直接
计算完整物理低谱余项。GI7 已排除局部 Gram 奇异通量；仍须支付
有限运输的累计真测度代价及其与真正标记的关系。固定正物理时间、足够大的固定物理盒、全部七个
电中心通道与中心中性真空补空间都必须同时覆盖。

本轮的局部几何困难明显缩小了，但真正的非微扰动力学不等式、空间延伸、
源与谱的连续极限匹配仍需证明。无外部独立模型复核、无新增 Lean 验证、
无完整4D相互作用 Gibbs 抽样；继承 ETD11 尾界仍未被独立审计。
当前新 GI 估计本身不依赖该尾界。
