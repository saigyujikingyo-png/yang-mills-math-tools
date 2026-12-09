# ETD40｜相对 Gram 可积性与真实正核谱证书

日期：2026-12-09。公开短名 **ETD40-PKR**。工作开始时暂用 ETD39；并发 ETD39 边界荷研究已经入库，因此公开轮次顺延，历史目录与 PM/PK/MN/SO 定理标识保持原样。

**本轮形成两条可继续攻坚的数学链：允许事后选择相对规范对齐的真实 Gram 逆矩控制，以及覆盖全部物理谱的正原生核残差证书。** 相互作用磁性 SU(2) 小图上已有完整连续 Haar 区间证书。原始四维模型上得到的主要新结论仍是解析接口和失败判据，尚未证明固定物理时间、格距一致的完整非真空收缩。

所有一般解析结论标为 **PROVED-DRAFT**；实际执行的小图区间结论单独标为 **EXACT-FINITE-CERTIFICATE**。三位协作代理与根代理为同模型内部审读，不构成独立外部复核。

严格计数：**17 个真实障碍—原文—回攻过程，保留 16 个新增 ETD 返回；SO1 因与并发 GI2 重合计零。距离用户约定的 20 个仍差 4 个。** 复放、直接推论、文献刷新、内部复核和发布均不充数。

## 1. 从最新仓库接续，而非停留在 ETD27

初始实际分支 HEAD 为 22df1319d068a766aaba15e5e0357a74a13317a3。本轮随后读入并发 c7e803a2 的完整 Gram/Ward/四次势谱研究，以及 ETD39 边界荷热窗与 PST20 源方差研究；整合基线已推进到 e1a424c19cc205fcf4473c560eec08178b52f046。详细阅读范围和去重见 [并发整合](etd39-positive-kernel-residual-20261209/CONCURRENT-INTEGRATION.md)。

目标始终是原始各向同性、连续 SU(2)、全部 Wilson 面元与精确 Gauss 投影的传递算子。记

\[
P_a=A_a/\lambda_0(A_a),\qquad
L=A_a^N,\qquad t=Na>0.
\]

需要在合适大的固定物理盒、固定正物理时间上控制

\[
q_{\rm phys}(t,a)=
\max\left\{
\|P_a^N|_{\mathcal H_0\ominus\mathbb C\Omega_a}\|,
\ \max_{\chi\ne0}\|P_a^N|_{\mathcal H_\chi}\|
\right\}.
\]

这里必须同时保留完整中性真空正交补和七个非平凡电中心扇区。单个源、固定有限表示截断或局部经典连接谱均不足以替代这个目标。即使获得有限物理盒的一致收缩，空间延伸、连续极限及源/真空谱匹配仍是后续独立任务。

ETD27 的有符号 Gram 响应和多薄带轨道平均仍是有效入口；后续研究已经显示：无符号占有率或匹配标签锁定不能直接解释为物理相关长度。本轮沿真实相对几何与完整谱证书两侧推进。

## 2. 真正允许“看完两个副本再对齐”的局部几何

### 2.1 四锚点的相对框架

取两个真实 Wilson 副本中的根化面元 holonomy，记其伴随旋转为 \(a_i,b_i\in SO(3)\)。所有根化茎和外部链接保持在实际共同测度中。定义

\[
\Lambda_4=
\min_{O\in SO(3),\,n\in S^2}
\sum_{i=1}^{4}|a_iOb_i^{-1}O^{\mathsf T}n-n|^2.
\]

这个最小化涵盖依赖全部已观察构型的相对规范对齐。它没有先固定一个对齐，再不加证明地把估计用于最优对齐。两个副本作独立根规范变换时，最小值保持不变。

私有链接按原始四维面元关联关系选取。冻结真正的其余变量后，每个私有链接仍服从实际连续 Haar 指数族，条件场满足 \(|H_i|\le6\beta\)；只有这些合法私有链接在该条件下独立。所有外部、根化茎、端点和最终薄带的相关性均保留。

精确 Hopf 纤维积分给出球面推前密度上界

\[
\frac{I_0(h)}{F_0(h)}
=1+\frac h2\frac{I_2(h)}{I_1(h)}
\le1+\frac h2.
\]

配合 \(SO(3)\times S^2\) 的五维覆盖，而不是只覆盖轴的二维集合，得到

\[
\boxed{
\Pr(\Lambda_4\le u\mid\text{真实外部})
\le \min\{1,C_0(1+3\beta)^4u^{3/2}\},
\quad C_0=7\,077\,888.}
\]

完整证明：[SO3](etd39-positive-kernel-residual-20261209/signed_occupation/SO3-UNIFORM-RELATIVE-FRAME.md)。

### 2.2 \(p=3/2\) 阈值不是覆盖法的假象

四锚点零集合可由

\[
a_i=R_n(\theta_i)Ob_iO^{\mathsf T}
\]

参数化。SO4 指定了一个真正非对角的基点，其 \(12\times9\) 切矩阵有行列式为 16 的九阶子式。零集合因而包含一个余维三的局部光滑子流形，并在该子流形的法向坐标满足 \(\Lambda_4\le C|z|^2\)。

有限 \(\beta\) 下实际条件密度严格为正，因此无权真实双副本测度满足

\[
\boxed{\mathbb E\Lambda_4^{-p}=\infty,\qquad p\ge3/2.}
\]

这排除了四锚点源无关高阶逆矩的企图。它没有断言每一个特别选择的反对称源都发散：源可能在退化集合上消失。与并发 GI1 的单副本共享轴 \(p<3\) 结论也不冲突；本处额外优化了三个相对根旋转参数。证明：[SO4](etd39-positive-kernel-residual-20261209/signed_occupation/SO4-SHARP-RELATIVE-MOMENT.md)。

## 3. \(O(\log\beta)\) 个真实锚点恢复所有固定逆矩

以下取 \(\beta\ge1\)，原始空间周期须容纳所示锚点走廊；固定物理盒细化到足够小时满足这一几何条件。定义归一化相对框架

\[
\Gamma_r=\frac1r\min_{O,n}
\sum_{i=1}^{r}|a_iOb_i^{-1}O^{\mathsf T}n-n|^2,\qquad
W_r=\Gamma_r^{-1}.
\]

SO5 在原始格点上构造间距三的锚点走廊；所有私有链接在完整四维作用中互不共面元，根化茎避开全部私有链接。没有删除跨组相互作用，也没有把薄带换成独立样本。

对固定 \(O,n\)，必须保留联合小球单纯形体积中的 \(1/r!\)。这样得到

\[
\Pr(\Gamma_r\le u\mid\text{真实外部})
\le\min\{1,C_0(4e\beta)^r u^{r-5/2}\}.
\]

对任意固定 \(p>0\)，只要

\[
r\ge2p+\frac52,\qquad
C_0(8e\beta)^{5/2}2^{-r}\le1,
\]

就有

\[
\boxed{\mathbb E[W_r^p\mid\text{真实外部}]
\le2(8e\beta)^p.}
\]

因此 \(r=O(\log\beta)\) 即可，常数和 \(p\) 依赖均显式。沿 \(\beta=O(\log(1/a))\) 的规定细化路径，走廊物理直径为

\[
O(a\log\log(1/a))\longrightarrow0.
\]

它为严格双副本物理谱窗给出完整源二次型控制。这里先作真实真空酉变换：\(d\pi_a=\Omega_a^2dU\)，\(\mathsf P_af=\Omega_a^{-1}P_a(\Omega_af)\)，\(\mathsf H_a=-a^{-1}\log\mathsf P_a\)。若 \(f\in L^2(\pi_a\otimes\pi_a)\) 属于 \(\mathsf H_a\otimes I+I\otimes\mathsf H_a\) 的严格 \([0,E]\) 谱窗，则

\[
\int W_r^p|f|^2\,d\pi_a^2
\le2e^{2aE}(8e\beta)^p\|f\|^2.
\]

这里是完整源叠加，不需要逐个源的稀有质量分母。继承 SN1/SN3/SN4 的实际条件导数论证，对每条原始链接，在 \(p=2\) 时还有

\[
\boxed{
\int W_r|\nabla_e f|^2\,d\pi_a^2
\le16\sqrt2e\,\beta^3
\sqrt{\Theta(\Theta-1)}\|f\|^2,\quad
\Theta=e^{2aE}.}
\]

固定 \(E\) 时，这是每条链接的 \(O(\beta^3\sqrt a)\) 价格。求和链接数、交换流的速度、散度、作用变化和全局支撑都尚未支付，不能从一个趋零的局部系数直接推出全局收缩。证明：[SO5](etd39-positive-kernel-residual-20261209/signed_occupation/SO5-GROWING-RELATIVE-ANCHORS.md)。

## 4. 仍有真实物理检测器：局部对齐不能完成全副本交换

对连通原始空间图 \(G=(V,E)\)，若某操作在允许各自任意站点规范变换后，仅修改链接集 \(S\)，却要实现完整物理副本交换

\[
[y_1]=[x_2],\qquad [y_2]=[x_1],
\]

那么实际正双副本测度下，几乎处处必须满足

\[
\boxed{|S|\ge b_1(G)=|E|-|V|+1.}
\]

理由很直接：任何未修改的循环都保留其 Wilson 迹，因而交换要求两个真实副本在该循环上具有完全相等的连续迹；这个事件的 Haar 测度为零。有限图只有有限个简单循环，所以结论同时覆盖依赖构型的自适应支撑和规范对齐。

三维周期空间切片上 \(|E|=3|V|\)，下界是 \(2|V|+1\)。树规范下交换全部弦坐标能达到这个支撑下界，但内部时间切片的所有受影响时间面元仍改变作用，其权重必须另付。

这是完整物理副本交换的支撑定理，不是原 ETD27 拓扑类别翻转的普遍不可能性定理，也不排除离散路径重接线、有符号积分抵消或大支撑交换。该支撑障碍同样存在于 U(1)，不能视作非阿贝尔禁闭特征。证明：[SO2](etd39-positive-kernel-residual-20261209/signed_occupation/SO2-PHYSICAL-SWAP-SUPPORT.md)。

## 5. 从真实原生列获得正的完整谱残差

令 \(L=A^N\)，并取偶数 \(N=2m\)，使中点仍是原始离散时间的实际传播。选取完整空间构型 \(x_i\)，连同全部八中心像。中点列为 \(h_i=A^{N/2}(\cdot,x_i)\)，传播列为 \(v_i=L(\cdot,x_i)\)。用列算子 \(V\) 和源 Gram \(T=(L(x_i,x_j))\)，在精确共同零空间上商去冗余后，定义

\[
F=VT^\dagger V^*.
\]

由真实中点特征投影，

\[
\boxed{0\le F\le L,\qquad E=L-F\ge0.}
\]

这修复了经验协方差近似的关键缺陷：两个正算子之差未必为正。原生构造得到的是实际正残差，遗漏的全部物理表示仍在 \(E\) 中。

八中心 Fourier 分块后的有限数据只需真实核矩阵 \(G_1,G_2,G_3\)，每一块的精确零空间一致；不按小数值本征值任意删源。PK2 进一步以其归一化热样本 Gram \(T_{\rm th}\) 选择 ridge，给出 \(\operatorname{cond}(T_{\rm th}+\delta I)\le1/\eta\) 的确定性条件数控制，并将真实残差价格与数据尺度相连；\(T_{\rm th}\) 与前述未除迹的原生 \(T\) 有不同的缩放。这个价格依赖继承 TC7 的发现事件，不能当成无条件四维估计。证明：[PK1](etd39-positive-kernel-residual-20261209/positive_kernel/PK1-ACTUAL-NATIVE-POSITIVE-COMPRESSION.md)、[PK2](etd39-positive-kernel-residual-20261209/positive_kernel/PK2-THERMAL-DATA-RIDGE.md)。

### 5.1 不对白化小 Gram 求逆的尖锐接受式

更一般地写 \(F=VR^{-1}V^*\le L\)，其中 \(R>0\) 按中心块构造，使 \(F\) 保持中心对称性，令

\[
B=V^*V,\qquad J=V^*LV,\qquad \|L-F\|\le\tau.
\]

对 \(x>\tau\)，构造每个中心块的 Hermitian 矩阵

\[
\boxed{
\mathcal K_\chi(x)=
J_\chi+(x-\tau)B_\chi-B_\chi R_\chi^{-1}B_\chi
-x(x-\tau)R_\chi.}
\]

PK3 证明其正惯性指数精确等于 MR1 尖锐 Schur 接受式的指数，包含 \(B\) 的精确零空间，以及 \(R\) 混合零方向的情形。无需 \(B^{-1/2}\)。

若所有带电块的正指数为零，中性块至多为一，并有真实中性试探 Rayleigh 下界 \(\ell>x\)，则

\[
\boxed{q_{\rm phys}\le x/\ell<1.}
\]

PK5 为原始 \(T,B,J\) 的区间误差、有理上 Gram、逆残差和中性 Rayleigh 商逐项提供预算。有限矩阵可判定条件保留全部未计算模式的 \(\tau\)，不能省掉该残差。证明：[PK3](etd39-positive-kernel-residual-20261209/positive_kernel/PK3-UNWHITENED-SHARP-INERTIA.md)、[PK5](etd39-positive-kernel-residual-20261209/positive_kernel/PK5-INTERVAL-GRAM-AND-INERTIA.md)。

### 5.2 为什么 \(L^2\) 很准仍然可能不合法

真实中性 Wilson 空间无限维，\(L\) 紧且本征值趋零。PK4 构造任意小的 \(L^2\) 列扰动，使近似列离开 \(\operatorname{Ran}L^{1/2}\)。这种扰动无论再小，都可能破坏 \(F\le L\)。

正确准入必须控制 \(L^{-1/2}\) 源能量范数，或使用仍然经过真实 \(L\) 传播的 Galerkin 源。已有的有偿修复给出算子范数残差预算；它不自动成为迹或 Schatten 矩预算。证明：[PK4](etd39-positive-kernel-residual-20261209/positive_kernel/PK4-ACTUAL-SOURCE-ENERGY-ADMISSION.md)。

## 6. 高阶矩把样本发现接到确定性谱证书

设

\[
C=\frac{L}{\operatorname{Tr}L},\qquad
Z_t=\operatorname{Tr}(P_a^N),\qquad \|C\|=Z_t^{-1}.
\]

**本节及 §6.1 同时归一化近似和残差：\(F_C=F/\operatorname{Tr}L\)、\(E_C=C-F_C\)，并将 \(E_C\) 简记为 \(E\)。** 如果实际热中点样本给出的子空间满足原生残差 \(\|E\|\le\eta/Z_t\)，则 \(\operatorname{Tr}E\le1\) 蕴含

\[
(\operatorname{Tr}E^p)^{1/p}
\le(\eta/Z_t)^{(p-1)/p}.
\]

有已支付的 \(Z_t\le Z_*\) 时，对 \(0<\eta<1\)、\(\gamma>1\)，取

\[
p\ge\max\left\{2,\left\lceil
\frac{\log(Z_*/\eta)}{\log\gamma}\right\rceil\right\},
\]

就把残差矩根控制到 \(\gamma\eta/Z_t\)。因此 PM1 将继承 TC7 的线性热迹发现预算接入完整确定性证书，避免固定二阶矩可能额外付出的热迹因子。原始核积分、精度、条件数和实际热迹上界仍需支付。证明：[PM1](etd39-positive-kernel-residual-20261209/PM1-LOGARITHMIC-MOMENT-CERTIFICATE.md)。

### 6.1 真正适应性的热对角拒绝采样

PM3 从实际热对角概率 \(\nu(dx)=C(x,x)dx\) 提议一个完整空间构型，按 \(E_k(x,x)/C(x,x)\) 接受，并加入其全部中心轨道。拒绝也计入提议次数。单节点更新满足

\[
E'=E-\frac{|E(\cdot,x)\rangle\langle E(\cdot,x)|}{E(x,x)}.
\]

残差非对角核可以为负，只有其非负对角用作接受率。条件平均严格给出

\[
\mathbb E[E_{k+1}\mid E_k]\preceq E_k-E_k^2,
\]

以及全部非交换高阶矩的漂移

\[
\mathbb E[\operatorname{Tr}E_{k+1}^p\mid E_k]
\le\operatorname{Tr}E_k^p-\operatorname{Tr}E_k^{p+1}.
\]

证明不使用错误的高次幂算子单调性，而在适当本征基中应用标量 Jensen 不等式。于是

\[
\mathbb E\operatorname{Tr}E_k^p
\le\left[Z_t+\frac{k}{p-1}\right]^{-(p-1)}.
\]

取 \(0<\delta,\eta<1\)，以及 \(p-1\ge\max\{1,\lceil\log[Z_*/(\delta\eta)]\rceil\}\) 和

\[
k\ge Z_*(p-1)(e/\eta-1),
\]

便以至少 \(1-\delta\) 的概率得到完整矩证书所需的 \(\tau_p\le\eta/Z_t\)。提议预算为

\[
O\!\left(\frac{Z_*}{\eta}
\log\frac{eZ_*}{\delta\eta}\right),
\]

总保留秩至多 \(8k\)。这是依赖实际热提议采样及积分认证的条件成本，不是廉价 Wilson 抽样算法，也未证明 \(Z_*\) 格距一致。证明：[PM3](etd39-positive-kernel-residual-20261209/PM3-THERMAL-REJECTION-MOMENT-DRIFT.md)。

## 7. 非交换矩可以计算，但必须保留其精度账

本节返回原始未除迹的算子尺度。对于 \(E=L-VV^*\)，定义

\[
B_j=V^*L^{j-1}V,\qquad
R_0=I,\qquad R_n=-\sum_{j=1}^n B_jR_{n-j}.
\]

PM2 由 trace-class Fredholm 有限秩扰动证明

\[
\boxed{
\operatorname{Tr}E^p=
\operatorname{Tr}L^p-
\sum_{j=1}^p j\,\operatorname{Tr}(B_jR_{p-j}).}
\]

矩阵乘法保持原顺序；不能使用交换二项式。已有原始积分后，有限代数开销为 \(O(p^2r^3)\)，并附有显式误差递推。负的“矩上界”会被拒绝，不靠截成零来制造成功。引用 Bornemann 原文时同时读取了勘误，不使用其已更正的扰动估计。证明：[PM2](etd39-positive-kernel-residual-20261209/PM2-NONCOMMUTING-CYCLIC-MOMENTS.md)。

PM4 进一步由有限秩 resolvent 推出

\[
E^q=L^q-\sum_{a+b+c=q-1}L^aVR_bV^*L^c,
\]

并在完整原始 Haar 空间上写成

\[
\boxed{\operatorname{Tr}E^{2q}
=\int|\mathcal E_q(x,y)|^2\,dx\,dy.}
\]

若原生列为 \(L(\cdot,x_i)\)，此表达式单独调用的最长原始核仅到 \(qt\)；直接 PM2 的 \(2q\) 阶式需要节点核到 \((2q+1)t\)。最终双端点积分仍含高维工作，不能称为总复杂度按同样比例下降。

若 \(\|\widehat{\mathcal E}_q-\mathcal E_q\|_2\le\epsilon_q\) 且 \(I_+\ge\int|\widehat{\mathcal E}_q|^2\)，则

\[
\boxed{\|E\|\le(\sqrt{I_+}+\epsilon_q)^{1/q}.}
\]

这把部分精度要求从极小矩数值移到残差幂的振幅范数。对于归一化目标 \(\eta/Z_t\)，振幅误差仍须达到 \(O((\eta/Z_t)^q)\)。正积分没有消除高精度成本，也不改变精确正近似的定义。原始量转成 \(C=L/\operatorname{Tr}L\) 时，积分和振幅分别除以 \((\operatorname{Tr}L)^{2q}\) 和 \((\operatorname{Tr}L)^q\)，归一化误差另计。证明：[PM4](etd39-positive-kernel-residual-20261209/PM4-POSITIVE-HAAR-EVEN-MOMENTS.md)。

## 8. 实际连续群验证：成功与失败都保留

### 8.1 同一无磁 cycle、同一传播时间的改进

在原 ETD36 的连续 SU(2) 四链接未填充 cycle 上，采用同样两个节点和同样 \(N=2\)。在 \(\beta=32\) 时，旧二阶方法的界约为 3.8426，不能认证；本轮原生/尖锐 Schur 的严格包围给出

\[
\boxed{q<0.8681,}
\]

实际已知全谱比约为 0.683246。并非通过增大传播时间取得改善。五组参数全部通过完整表示尾区间检查。该图没有空间磁面元，只有全局两扇区，不能冒充四维八扇区证书。[代码与结果](etd39-positive-kernel-residual-20261209/positive_kernel/NATIVE-SU2-CYCLE-CHECK.md)。

### 8.2 真正含磁性面元的完整 Haar 证书

MN1 研究四条原始空间链接、一个真实磁面元的填充方形。精确 Gauss 约化后的完整物理算子是

\[
A=M K_\beta^4M,\qquad M^2=e^{\beta(\cos\theta-1)}.
\]

全部相互作用保留。字符融合将真实磁性列 Gram 写成正 Bessel 系数的有限组合，所有未计算表示和混合尾由解析界支付。使用 90 位向外有理区间；浮点特殊函数不参与接受判定。

下面给出完整非真空比率的上界；成功项显示值向上舍入：

| \(\beta\) | 单位元节点 \(x=1\) | 热尺度节点 \(x=1-1/\beta\) | 固定节点 \(x=1/2\) |
|---:|---:|---:|---:|
| 1 | 0.010592330 | 0.003725754 | 0.003841057 |
| 4 | 0.096125864 | 0.042608003 | 0.072579044 |
| 16 | 0.079811040 | 0.032804086 | 3.051055236，拒绝 |
| 64 | 0.077000620 | 0.031173260 | 19006.711463，拒绝 |

共 12 项节点证书，10 项得到 \(q<1\)，2 项正确拒绝该节点。另在 \(\beta=4,x=3/4\) 上执行实际非交换二阶矩，严格改进到

\[
\boxed{q\le0.040480173}
\]

，相比 trace 残差的 0.042608003 更锐利。二阶矩复放计零新增 ETD。该填充方形没有非收缩空间循环，因此没有目标 torus 的七个非平凡电中心扇区；表格证明的是其完整类函数物理谱。[MN1 完整证明](etd39-positive-kernel-residual-20261209/magnetic_native/MN1-ACTUAL-MAGNETIC-NATIVE-CERTIFICATE.md)。

## 9. 为什么固定坏节点无法靠提高矩阶挽救

MN2 在真实填充循环上证明：固定有限组节点若与磁井保持正距离，其原生正近似的迹相对真实 Perron 根趋于零。因此 \(\|A-F\|/\lambda_0(A)\to1\)。表格中的失败不是仅由浮点误差造成；错误节点范围可能漏掉真实主要方向。

回到原始四维 Wilson 空间切片时，不能把“每条链接接近单位元”当成物理判据。MN3 使用

\[
D(U)=\sum_p(1-\operatorname{Re}U_p),\qquad
\delta_{\mathcal G}(U,V)^2=
\min_g\sum_e[1-\operatorname{Re}(U_e(g\cdot V)_e^{-1})].
\]

原始面元几何给出

\[
|\sqrt{D(U)}-\sqrt{D(V)}|\le4\delta_{\mathcal G}(U,V),
\]

从而

\[
\boxed{D(V)+2\delta_{\mathcal G}(U,V)^2\ge D(U)/9.}
\]

完整 Gauss 积分与原始 Wilson 核随之给出原生列指数曲率代价。对于固定有限、规范不等价且 \(D_*>0\) 的节点，并保留全部中心像，

\[
\frac{\operatorname{Tr}F}{\lambda_0(A)}
\le2r\exp\left[
-\frac{\beta D_*}{9}
+\frac{9|E|}{2}\log\beta+20|P|+C_*|E|
\right],
\]

附有显式 Gram 阈值。这是单步固定图的真实 Perron 归一化失败判据。体积价格完整展示；不能推广成随格距增长的失败结论，也不能直接用于 \(A^N\) 的增长传播时间。纯规范场和平坦 toron 的 \(D=0\)，不会被该定理错误排除。

证明：[MN2](etd39-positive-kernel-residual-20261209/magnetic_native/MN2-OFF-WELL-NATIVE-NO-GO.md)、[MN3](etd39-positive-kernel-residual-20261209/magnetic_native/MN3-ORIGINAL-WILSON-GAUGE-QUOTIENT.md)。

## 10. 冻结复放与证据等级

七个未改程序已在新目录执行，全部 exit 0 / PASS，stderr 为空，脚本和结果逐字节匹配作者冻结版本。[完整复放记录](etd39-positive-kernel-residual-20261209/REPLAY.json) 保留输入依赖、SHA-256、实际命令及时间。

| 检查 | 实际范围 |
|---|---|
| PK 有理代数 | 135 个精确测试族；奇异 Gram、非交换惯性、误差预算、慢模式控制 |
| 原生 cycle | 5 组完整连续 SU(2) 全尾区间证书 |
| 磁性填充方形 | 12 组节点证书及 1 组完整二阶矩证书，11 通过、2 拒绝 |
| PM1–PM3 | 84 个非交换矩恒等式、72 个高矩漂移及独立的零空间/精度控制 |
| PM4 | 18 个幂恒等式、18 个无白化原生幂、18 个平方积分恒等式、12 个完整误差预算 |
| 相对框架 | 136,512 个原始四维面元关联，九阶子式 16，4,096 个边子集，64 组连续树/弦交换，Hopf 积分诊断 |
| 规范曲率 | 2,097 项精确整数几何、规范、中心作用和平坦 toron 控制 |

这些计数有明确的测试族结构，不能相加当作独立 Gibbs 样本。连续 Haar 诊断与有理区间证明分开记录。没有 Lean 核执行、外部独立模型审查、完整相互作用四维 Gibbs 抽样或增长格点的区间谱证书。继承的 ETD11 概率尾界与部分源窗输入也未在本轮独立重证。

## 11. 下一主攻缺口

### P1-ACTUAL-RELATIVE-FRAME-SIGNED-LOSS

现在有可事后对齐、固定逆矩可积、完整源窗可用的真实相对框架。下一步必须把它接到实际匹配/重接线操作的有符号损失或条件源方差，而不是继续降低单个局部常数。

相对框架由伴随 holonomy 构成，对中心符号仍不敏感；它本身不能判断目标奇类别。需要证明保留中心与源相位的具体比较，支付全部改变的原始面元、流的散度和支撑。若所选操作实现完整物理副本交换，则须满足 SO2 支撑下界；PST20 的完整条件源方差项也不能删除。

### P1-ACTUAL-NATIVE-POSITIVE-RESIDUAL

正原生近似、完整剩余谱、区间接受式及高阶矩评估链已经明确。缺口是实际四维长传播核及其可认证积分、有效热尺度源位置、真实热迹或源能量预算，并最终取得一个固定物理时间上严格小于一的全中性/电扇区比率。

优先考察能保留跨界面荷关联的全局传播列。并发 ETD39 已在其注明的实际占有率假设下排除独立中性乘积试探，因此不能通过局部中性化来省掉边界荷。PM/MN 结果也没有证明热节点容易采样，或恒定数量节点足以覆盖增长体积。

与原有 **P1-ACTUAL-PHYSICAL-GRAM-SIGNED-COMPARISON**、**P1-ACTUAL-PHYSICAL-REPLICA-SOURCE-VARIANCE**、**P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING** 一并保留。完整源覆盖、空间延伸、连续极限和物理质量间隙继续为 **OPEN**。

## 12. 原文与交付入口

- [完整包与定理地图](etd39-positive-kernel-residual-20261209/README.md)。
- [真实触发、去重与 16/20 台账](etd39-positive-kernel-residual-20261209/EVENT-LEDGER.json)。
- [原始证明阅读记录](etd39-positive-kernel-residual-20261209/SOURCES.md)；各子包进一步记录精确 PDF 版本、页码、范围与散列。
- [同模型内部审读与修正](etd39-positive-kernel-residual-20261209/REVIEW.md)。
- [待证输入](etd39-positive-kernel-residual-20261209/OPEN-INPUTS.md)。
- [冻结文件校验](etd39-positive-kernel-residual-20261209/SHA256SUMS)。

本轮使用的 Nyström 投影、Douglas 分解、有限秩 resolvent、Fredholm 恒等式、小球覆盖和管状邻域机制均归功于原始文献；新增研究信用只在其返回真实 Wilson 障碍时计算。未将文献工具、并发推导或一个程序里的大量测试称作多个突破。

