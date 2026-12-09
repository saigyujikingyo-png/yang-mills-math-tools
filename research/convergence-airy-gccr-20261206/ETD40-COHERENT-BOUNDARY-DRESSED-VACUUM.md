# ETD40｜热荷相干、真实联合真空与准备深度

2026-12-09。完整标识 **ETD40-COHERENT-BOUNDARY-DRESSED-VACUUM**；与并行 ETD40-PKR、ETD40-BDR 区分，并已接入晚到的 ETD41-BCV。目标继续是 **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**。

**这一轮给出了实际跨界磁作用要求的邻荷相干约束，构造了局部曲率仍小却与真空正交的真实物理向量，并在完整连接的有限 Wilson 区域上支付了联合真空准备的深度成本。** 共边双面上的显式联合真空与另一边的 ETD40-BDR 重合，已合并研究信用；它的具体一步准备和完整消元界在这里补齐。四维联合细化上的非微扰收缩仍然 **OPEN**。

严格记录 **11 个实际障碍—原文—回攻过程，晚到并发去重后保留 8 个新增返回，20 个配额缺 12 个**。BA2、DV1 的主要结果与 BDR 重合，R1 的中心相位主结果与 BCV-IR1/IR2 重合，三项计零；保留其完整证明、检查及有限补充，不把直接推论拆为新循环。参见 [事件账本](etd40-dressed-boundary-20261209/EVENT-LEDGER.json) 与 [并发整合](etd40-dressed-boundary-20261209/CONCURRENT-INTEGRATION.md)。

所有新解析结论保持 **PROVED-DRAFT**；依赖实际全窗占有率的结论同时标明 **CONDITIONAL**。本轮浮点检查不升级为区间谱证书。同团队冷读与冻结重放均已执行，不是外部模型复核或 Lean 验证。

## 1. 接续与共同对象

起点为 `e1a424c19cc205fcf4473c560eec08178b52f046`，完整读入 ETD39、ETD38-GRAM 及 PST20 的相关证明。发表前再次同步到 `d40e0478e61623c76158b1da538c68f610002103`，读入 [ETD40-PKR](ETD40-POSITIVE-KERNEL-RELATIVE-FRAME.md) 和 [ETD40-BDR](ETD40-BDR-JOINT-BOUNDARY-RANK-DRESSED-TRIAL.md)。后者的两平面联合秩下限比本轮 BA2 的单点拼合更强，予以保留和引用。随后共享头又推进到 `aa3c6a90c331fc85ab675ece0ff6a176d6e5e7ea`，完整读入 [ETD41-BCV](ETD41-BOUNDARY-COHERENCE-SIGNED-SOURCES.md) 及其相干、薄条和相位证明；最终再撤回 R1 的重合计数。

在完整 Gauss 物理空间上记

\[
A=MKM,\qquad G=K^{1/2}M^2K^{1/2},\qquad
\lambda=\lambda_0(A)=\lambda_0(G),
\qquad F_\theta=\mathbf1_{[\theta\lambda,\lambda]}(G).
\]

原始空间面元为 \(W_p=\operatorname{Tr}U_p/2\)，亏损 \(D_p=1-W_p\in[0,2]\)。实际全窗口应用继承 ETD39 的

\[
F_\theta D_pF_\theta\preceq\frac{C_*}{\theta\beta}F_\theta.
\tag{1.1}
\]

这里保留原始未钉扎、无扭转模型、ETD39/SD5 的 dyadic 周期与反射正性条件，以及 closing-tree 自由能输入的待独立审计状态。真空专用结论可改用 AT2 的较弱输入
\(\langle\Omega_G,D_p\Omega_G\rangle\le C_{\rm vac}/\beta\)，不需要把 SD5 的全窗版本当作已独立验证。

\(F_\theta\) 是相对单步传递窗，并不等同于格距一致的有限物理能窗。后者在小格距时包含在任意固定 \(\theta<1\) 的窗口内；反向包含不成立。本文也不假定 Wilson \(K^{1/2}\) 具有非负积分核。

## 2. 实际磁作用不仅要求热荷，还要求相邻完整荷块相干

[BA3 完整证明](etd40-dressed-boundary-20261209/boundary_audit/BA3-ACTUAL-CHARGE-COHERENCE.md)。在一个跨界面元的切换顶点，只旋转左侧原始链接，记部分规范荷投影为 \(Q_m\)。整个部分荷空间满足

\[
Q_nW_pQ_m=0\quad(n\ne m\pm1),\qquad
\boxed{\|Q_{m+1}W_pQ_m\|\le\tfrac12.}
\tag{2.1}
\]

这不是类函数子空间上的猜测。完整 \(S^3\) 角向分量的归一 Gegenbauer 系数为

\[
a_{m\ell}=\frac12\sqrt{1-\frac{\ell(\ell+1)}{(m+1)(m+2)}}\le\tfrac12.
\]

实际轨道映射 \((\mathcal Tf)(U,g)=f(R_{L,x}(g)U)\) 是 Haar 等距映射，将此界带回所有原始链接、无限内部重数及真实复相位。无需假定外部构型独立。

令 \(\psi_m=Q_m\psi\)、\(u_m=\|\psi_m\|\)、\(B_m=2Q_{m+1}W_pQ_m\)。对任意单位向量有精确正分解

\[
\boxed{
1-\langle\psi,W_p\psi\rangle
=\frac12\left[u_0^2+\sum_m(u_{m+1}-u_m)^2\right]
+\sum_m\left[u_mu_{m+1}
-\operatorname{Re}\langle\psi_{m+1},B_m\psi_m\rangle\right].}
\tag{2.2}
\]

两项逐项非负。代入 (1.1)，振幅的离散梯度代价与真实磁块的相干损失均为 \(O((\theta\beta)^{-1})\)。尤其

\[
\sum_m u_mu_{m+1}
\|\widehat\psi_{m+1}-B_m\widehat\psi_m\|^2
\le\frac{2C_*}{\theta\beta},
\qquad
\sup_m\|Q_m\psi\|^2\le\sqrt{\frac{2C_*}{\theta\beta}}.
\tag{2.3}
\]

因此选择“几个位于 \(\sqrt\beta\) 附近的荷值”仍会丢失真实低窗。任意位置的 \(s\) 个荷值组成的集合 \(S\) 满足

\[
\boxed{
\frac{\|Q_SGQ_S\|}{\lambda}
\le\min\left\{1,3\left(\frac{C_*s^2}{2\beta}\right)^{1/3}\right\}.}
\tag{2.4}
\]

\(s=o(\sqrt\beta)\) 时整个压缩 Rayleigh 权重趋零。这个结论覆盖真实全向量及所有窗口内物理扇区；它仍是必要结构，尚未生成质量。

## 3. 更锐的荷准入与并行联合秩结果

[BA1](etd40-dressed-boundary-20261209/boundary_audit/BA1-JOINT-ORBIT-CAPACITY.md) 利用 SU(2) 逆面元亏损在 Haar 轨道上的可积性，将 ETD39 低荷投影的幂从 \(6/5\) 改为 \(2\)：

\[
\boxed{\|Q_{x,\le J}F_\theta\|^2
\le\min\left\{1,\frac{3c_H^{2/3}C_*}{\theta}
\frac{(J+1)^2}{\beta}\right\},\qquad
c_H=\frac{4\sqrt2}{3\pi}.}
\tag{3.1}
\]

对 \(b\) 个具有私有见证面元的切换点，任意相关联合荷集合 \(S\) 的轨道评价维数
\(\mathcal D_S=\sum_{\mathbf m\in S}\prod_i(m_i+1)^2\) 满足

\[
\|Q_SF_\theta\|^2
\le\min\{1,\mathfrak c_bC_*\mathcal D_S^{2/(3b)}/(\theta\beta)\},
\qquad \mathfrak c_b<10.
\tag{3.2}
\]

轨道 Peter–Weyl 容量不是 bulk 低能维数，也不能直接叫作 tensor bond dimension。

指定原始链接左右划分上的 Schur 分解为

\[
\rho_L=\bigoplus_{\mathbf m}p_{\mathbf m}
\frac{I_{V_{\mathbf m}}}{d_{\mathbf m}}\otimes\sigma_{\mathbf m},
\qquad d_{\mathbf m}=\prod_x(m_x+1).
\tag{3.3}
\]

本轮 [BA2](etd40-dressed-boundary-20261209/boundary_audit/BA2-ACTUAL-BOUNDARY-ENTANGLEMENT.md) 据此得到 \(S(\rho_L)\ge(b/2)\log\beta-O_\theta(b)\) 及显式 Schmidt 容量界。**这个主要返回与并行 BDR-R1 重合，最终计零。** BDR-R2 进一步利用两平面的生成森林及实际联合高荷预算，在其增长几何与继承条件下将必要原始 Schmidt 秩推进到 \(\log R\gtrsim s\log\beta\) 的指数，而非本轮单点拼合的 \((s/2)\log\beta\)。不能把较弱版本包装为新的最优边界。

这些是原始链接张量划分的表示配对成本。规范对称实现可以符号化保留精确 singlet，并继续压缩内部重数；秩下限不否定这种做法。保留表示维数也没有支付重数块的真正动力学。

## 4. 同一组完整单侧态，仍可有完全不同的实际传播

[R1 完整证明](etd40-dressed-boundary-20261209/R1-ACTUAL-SAME-MARGINAL-PHASE-OBSTRUCTION.md)。**此节中心相位反例与晚到的 BCV-IR1/IR2 核心重合，最终计零。** 两侧完整边际保持及下面的物理时间界作为补充保留，不另拆循环。设
\(U_x=R_{L,x}(-I)\) 是一个切换点的部分中心作用。它是物理酉算子，保持动能，并使见证面元 \(U_xW_pU_x=-W_p\)。Gauss 不变性保证 \(U_x\Omega_G\) 与 \(\Omega_G\) 的**两侧完整约化密度矩阵完全相同**。联合荷概率与每个固定荷块内的两侧约化重数矩阵也相同；联合纯化及跨荷相位会改变。

反对易关系给出

\[
\|F_\theta U_xF_\theta\|^2\le\frac{2C_*}{\theta\beta}.
\]

对 \(v=U_x\Omega_G\)，实际 \(N\) 步 Rayleigh 比满足

\[
\boxed{r_N(v)=\langle v,(G/\lambda)^Nv\rangle
\le\theta^N+\frac{2C_*}{\theta\beta}.}
\tag{4.1}
\]

在固定物理时间 \(N=\lceil t/a\rceil\)，取 \(\theta=1/2\)，右侧为 \(2^{-N}+4C_*/\beta\to0\)。真正真空的同一 Rayleigh 比恒为 1。完整单侧 tomography 因而仍不能确定正确的跨界相位与 Perron 分母。

多个私有开关的中心去相干同样有精确上界

\[
\operatorname{Tr}\rho_{\rm deph}(G/\lambda)^N
\le2^{-b}+(1-2^{-b})(\theta^N+2C_*/(\theta\beta)).
\tag{4.2}
\]

其中外部 Wilson 变量从未独立化。不过这些中心翻转态具有大的跨界曲率，因此还需更强的反向检验。

## 5. 即使所有空间面元仍有小亏损，真空方向也可能完全错误

[R2 完整证明](etd40-dressed-boundary-20261209/R2-LOW-CURVATURE-ORTHOGONAL-GLUING.md)。这一结果只用实际真空的 \(C_{\rm vac}/\beta\) 亏损输入，不使用完整窗口的 RP 条件。

对精确真空荷概率 \(p_m=\|Q_m\Omega_G\|^2\)，(2.2) 给出 \(p_{\max}\le\sqrt{2C_{\rm vac}/\beta}\)。当 \(p_{\max}\) 足够小时，可构造可数闭合圆内接多边形，以 \(p_m\) 为有序边长。其边方向 \(e^{i\phi_m}\) 满足

\[
\sum_m p_me^{i\phi_m}=0,\qquad
\sup_m|e^{i\phi_{m+1}}-e^{i\phi_m}|\le7p_{\max}.
\tag{5.1}
\]

证明不是把有限多边形存在性直接推广到无限维：文件明确构造半径、控制可数中心角总和及绝对收敛的闭合级数。BA3 的实际正分解同时给出

\[
\sqrt{d_p(U_\phi\psi)}\le\sqrt{d_p(\psi)}+
\frac1{\sqrt2}\sup_m|e^{i\phi_{m+1}}-e^{i\phi_m}|,
\quad U_\phi=\sum_m e^{i\phi_m}Q_m.
\]

因此存在原始完整物理空间中的 \(v=U_\phi\Omega_G\)，满足

\[
\boxed{
\langle\Omega_G,v\rangle=0,\quad
\rho_L(v)=\rho_L(\Omega_G),\quad\rho_R(v)=\rho_R(\Omega_G),\quad
\langle v,D_pv\rangle\le\frac{64C_{\rm vac}}\beta
\ \text{对每一个原始空间面元 }p.}
\tag{5.2}
\]

非切换面元的期望甚至逐一不变。局部相邻相位只改变 \(O(\beta^{-1/2})\)，但整段热荷范围上的相位绕转足以使真空重叠严格为零。

这明确排除“正确两侧态 + 小空间曲率足以选定真空”的准入原则。由于 \(\Omega_G\in v^\perp\)，任何 \(N\ge1\) 都有

\[
\|P_{v^\perp}G^NP_{v^\perp}\|=\lambda^N,
\qquad
\frac{\|P_{v^\perp}G^NP_{v^\perp}\|}{\langle v,G^Nv\rangle}\ge1.
\tag{5.3}
\]

**没有证明这个 \(v\) 属于固定物理能量窗，也没有从小空间曲率推出小激发能。** 它是试探真空判据的反例，不是质量间隙的反例。

## 6. 实际共边双面上，联合真空已经可以明确构造

[DV1 完整证明](etd40-dressed-boundary-20261209/dressed_vacuum/DV1-ACTUAL-COUPLED-VACUUM.md)。保留七条原始链接、两个磁面、共享动能、完整 Gauss 约束和全部融合通道。SC6/SK1 已证明其完整 Hilbert–Schmidt 冷极限；这里复用，不重新计数。

令 \(D(U)=1-\operatorname{Re}U\)，\(\gamma_\mu=\sqrt{\mu^2+4\mu}/(2\mu)\)，定义

\[
f_\beta(U,V)\propto
\exp\{-\beta[\gamma_5(D(U)+D(V))+
\tfrac12(\gamma_3-\gamma_5)D(UV^{-1})]\}.
\tag{6.1}
\]

这个相对 holonomy 项属于试探波函数，没有增加真实作用面元。真实 Haar 归一化和全局 Gaussian 支配给出
\(\langle f_\beta,Af_\beta\rangle/\lambda\to1\)。精确取

\[
v_\beta=\frac{K^{1/2}Mf_\beta}{\sqrt{\langle f_\beta,Af_\beta\rangle}},
\]

则其 \(G\) Rayleigh 比与真空重叠平方也趋于 1；完整消元比趋于
\(\rho_3^2=0.0435607626104\ldots\)，其中
\(\rho_\mu=2/(\mu+2+\sqrt{\mu^2+4\mu})\)。

**(6.1) 及实际 A/G 储备已由并行 BDR-R3 同步得到，因此本轮 DV1 主返回最终计零。** 本轮保留逐步推导、热荷支持、数值重放及以下更简单的准备对照。

直接使用一次实际传播

\[
v_\beta^{(1)}=G1/\|G1\|=K^{1/2}M^21/\|K^{1/2}M^21\|
\]

已满足冷极限

\[
r_1\to0.9966153769604\ldots,\qquad
|\langle v_\beta^{(1)},\Omega_G\rangle|^2\to0.9964773952032\ldots,
\]

\[
\boxed{\limsup_{\beta\to\infty}
\frac{\|P_{(v_\beta^{(1)})^\perp}GP_{(v_\beta^{(1)})^\perp}\|}
{\langle v_\beta^{(1)},Gv_\beta^{(1)}\rangle}
\le0.0470892995842\ldots<0.05.}
\tag{6.2}
\]

因此不能声称显式相对环项是取得任何有效储备的必要条件。实际一步磁性准备本身已经带入了荷、相位和共享动能。

在 \(\beta=16\)、截止 30、完整融合基底维数 7816 的浮点诊断中：

| 同一个实际有限矩阵中的量 | 一次实际 \(G1\) 准备 | 联合 holonomy 试探 |
|---|---:|---:|
| Rayleigh / Perron | 0.997091533881 | 0.999983285865 |
| 真空重叠平方 | 0.996970003214 | 0.999982570843 |
| 完整消元上界 | 0.046637762468 | 0.043621640313 |

同矩阵的第二特征值比为 0.043604242043。这里没有区间本征求解；解析无限表示结论依赖完整固定图算子收敛。有限图成功不能逐面推广。

## 7. 完整连接的原始 Wilson 区域：准备深度可以计算

[DV2 完整证明](etd40-dressed-boundary-20261209/dressed_vacuum/DV2-CONNECTED-WILSON-DRESSING-DEPTH.md)。取全部 \(L\times L\) 原始填充平面方格，保留每条链接及每个磁面，不把方格拆成独立小图。对象有自由空间边界，没有目标三维 torus 的全局电通量。极限顺序为：**固定 \(L\) 先取 \(\beta\to\infty\)，再扩大 \(L\)**。

试探向量直接由实际完整算子生成：

\[
v_{n,\beta}=G_\beta^n1/\|G_\beta^n1\|.
\]

设 \(V=K^{1/2}M\)，精确恒等式
\(G^n1=VA^{n-1}M1\) 先把常数种子变为可控制的局域化向量。这样没有把 Euclidean 极限中的非 \(L^2\) 常数种子直接传过算子范数收敛。

继承 SK1/SK2 的完整固定图收敛并使用 IG2 的 Gaussian 积分，得到所有模式的实际冷极限：

\[
\mu_{jk}=4\sin^2\frac{j\pi}{2(L+1)}+4\sin^2\frac{k\pi}{2(L+1)},
\quad\epsilon_{jk}=2\operatorname{arsinh}(\sqrt{\mu_{jk}}/2),
\]

\[
F_{L,n}=\prod_{j,k=1}^L(1-e^{-4n\epsilon_{jk}})^{3/2},
\qquad
R_{L,n,N}=\prod_{j,k=1}^L
\left[\frac{1-e^{-4n\epsilon_{jk}}}{1-e^{-(4n+2N)\epsilon_{jk}}}\right]^{3/2}.
\tag{7.1}
\]

这是规范不变向量的完整坐标积分，不是把未投影 Fock 热迹等同于物理热迹。

若 \(n_L=o(L)\)、\(N_L/(L+1)\to\tau>0\)，则 \(F,R\to0\)，而真实完整传播谱比趋于 \(e^{-2\pi\sqrt2\tau}<1\)。该试探族的完整消元证书因此失败；固定深度时，一步 Rayleigh 还按面积指数衰减。这是对试探准备深度的必要成本，未声称所有可能的真空算法都需此深度。

正向取

\[
n_L=N_L=\left\lceil\frac{L+1}{2}\right\rceil.
\]

全部模式的可求和尾界给出 \(F\ge0.9810453044\ldots\)、真实 \(q_N\le0.1010205144\ldots\)，从而

\[
\boxed{\sup_L\limsup_{\beta\to\infty}
\frac{\|P_{v_{n_L,\beta}^\perp}G_\beta^{N_L}P_{v_{n_L,\beta}^\perp}\|}
{\langle v_{n_L,\beta},G_\beta^{N_L}v_{n_L,\beta}\rangle}
\le0.1203414322\ldots<0.13.}
\tag{7.2}
\]

文件包含 \(<0.13\) 的严格有理上界，不以小数舍入为证明。**没有给出 \(\beta_0(L)\) 的增长控制，不能交换这里的极限，也不能宣称已覆盖 \(\beta\asymp\log L\)。** 这个构造同样可在 U(1) 做出；它解决有限盒准备，不产生非阿贝尔无限体积质量。

![完整连接 Wilson 方格的准备深度对照；先固定 L 取 beta 无穷，再增长 L](etd40-dressed-boundary-20261209/preparation-depth.svg)

图由已冻结的全部模式结果生成。左侧固定一次准备的真 Rayleigh 分母随区域增长消失；右侧直径阶准备保留完整消元储备。横向传播时间也按所示 N 增长，不能把这张图读成固定物理时间下的无限体积有隙。

## 8. 有质量 Gaussian 对照：固定晶格深度确实可能不够

[IG1](etd40-dressed-boundary-20261209/infrared_gaussian/IG1-COHERENT-FULL-MODE-VACUUM.md) 对完整 Gaussian 真空宽度 \(\Gamma\)、能量 \(E\) 与任意正试探宽度 \(B\) 给出精确非交换公式。令
\(C=\Gamma^{-1/2}B\Gamma^{-1/2}\)、\(Z=(I-C)(I+C)^{-1}\)、\(Z_t=e^{-tE/2}Ze^{-tE/2}\)，则平方 fidelity 与真实时间 Rayleigh 为

\[
\mathcal F=\det(I-Z^2)^{1/2},\qquad
\mathcal R_t=\sqrt{\frac{\det(I-Z^2)}{\det(I-Z_t^2)}}.
\]

\(-\log\mathcal F=\sum_j\log\cosh(\tfrac12\log\lambda_j(C))\)：需要支付全部模式累计的相对协方差误差。仅保证每个模式的热尺度不够。完整有限盒热预算给出
\(\mathcal F\le\mathcal R_t\le\mathcal Z(2t)^{1/2}\mathcal F\)。

[IG2](etd40-dressed-boundary-20261209/infrared_gaussian/IG2-INTEGRATED-SLAB-DEPTH.md) 真正积分最近邻 Gaussian 作用的 \(N\) 层。对完整三维格点场、质量 \(m>0\)、所有模式包括零动量，令 \(\ell=Na\)，则

\[
B_N^D=\Gamma_a\coth(\ell E_a),\quad B_N^N=\Gamma_a\tanh(\ell E_a),
\quad
\boxed{\mathcal F_{a,\ell}=\mathcal Z_a(4\ell)^{-1/2},\quad
\mathcal R_{a,\ell}(t)=
\sqrt{\frac{\mathcal Z_a(4\ell+2t)}{\mathcal Z_a(4\ell)}}.}
\tag{8.1}
\]

固定正物理厚度给出格距一致的正储备。若 \(a/\ell\to0\) 且 \(\ell\to0\)，三维实标量满足

\[
-\log\mathcal F\sim-\log\mathcal R_t
\sim\frac{\pi^2L^3}{11520\ell^3}.
\tag{8.2}
\]

这个失败发生在真实质量已经为正的模型中。取 \(L=4,m=1,t=1\)、每向 64 点，全部 262144 模式的结果是：一层准备 \(\log\mathcal R=-304.431793\)，八层即物理厚度 0.5 时 \(\mathcal R=0.8077898\)、\(\mathcal F=0.7986216\)；同一模型的真实物理谱隙约为 0.9998373。不能将试探分母崩溃误读为物理无隙。

[IG3](etd40-dressed-boundary-20261209/infrared_gaussian/IG3-LOCALITY-PRICE.md) 分别证明固定晶格范围、平移不变 Gaussian precision 的体积级累计损失，以及固定深度局部 Gaussian 酉电路的严格有限协方差范围障碍。后者在注明条件下给出 \(\mathcal R_t=O(a^{1/4})\)。这些结论不覆盖非 Gaussian、多尺度、增长范围、带非零远程尾部的连续时间演化或非酉实际积分。

## 9. Maxwell 对照现在包括完整零模与通量

[IG4](etd40-dressed-boundary-20261209/infrared_gaussian/IG4-COMPLETE-MAXWELL-SECTORS.md) 明确采用自由紧 U(1) 连续 Maxwell，作用 \(S=(4e^2)^{-1}\int F^2\)，空间为边长 \(L\) 的三维 torus，\(\theta=0\)。它不是紧 U(1) Wilson 格点模型。

保留 toron 角变量、所有整数电荷通量、所有磁束 bundle 及两个横向偏振，有

\[
\mathcal H=\bigoplus_{b\in\mathbb Z^3}
L^2(\mathbb T^3_{\rm toron})\otimes\mathcal F_{\rm transverse},
\]

\[
\boxed{\Delta(L)=\frac1L\min\left\{\frac{e^2}{2},
\frac{2\pi^2}{e^2},2\pi\right\}.}
\tag{9.1}
\]

因此固定物理时间的完整非真空比在 \(L\to\infty\) 时趋于 1。良好热荷、精确 Gauss、完整正传播及可构造联合态都可以与此并存。

实际 toron 热核准备还显示，扩大体积时 trial Rayleigh 可以保持正，而真空重叠趋零；此时固定盒热预算已经发散，不可无条件套用 IG1 的比较常数。这再次要求把 Rayleigh 储备和完整非真空收缩分别支付。

## 10. 证据与冻结重放

[四份程序](etd40-dressed-boundary-20261209/run_frozen_checks.py) 在新目录按字节复制后执行，全部退出 0、stderr 为空。三份结果与作者版本逐字节相同；第四份排除记录的运行秒数后通过声明的数值比较。脚本 SHA256 在复制前后不变，详见 [REPLAY.json](etd40-dressed-boundary-20261209/REPLAY.json)。

| 检验 | 实际范围 |
|---|---|
| 原始空间面元 | 9720 面元关联；77 个私有见证；240 个连续四元数符号恒等式 |
| 根链实际连续 SU(2) | 7 个单面元谱模型、35 个全窗反对易比较；60 个闭合多边形诊断及 3 个实际低曲率正交试探 |
| 边界荷 | 625 个精确逆亏损积分；2145 个完整角向有理系数；66 个连续积分；5 个复向量正分解；4 个实际连续谱模型 |
| 共边双面与连接区域 | 117 个精确融合恒等式；6 个连续 SU(2) 截止谱；24 个全模式深度求值（其中有重复参数，仅称求值次数） |
| 完整 Gaussian | 48 个非交换 determinant；3 个独立热核求积；16 个去重后的 slab 行；6 个局部磁试探、4 个空间链、18 个非局部核积分 |

这些数目不是独立 Gibbs 样本数。原始面元计数是三维空间切片几何；没有把它写成完整四维抽样。有限截止浮点谱、解析全尾证明、精确有理恒等式分别记录。并行 PKR 的小图区间证书保留其原证据等级，本轮没有将其重跑或冒认为自己的证书。

同团队根代理和三位协作代理进行了互相冷读。SD5/RP/closing-tree、AT2 及固定图 HS 输入的完整外部审计仍待完成；未运行 Lean、外部模型、原始四维 Gibbs 或联合细化全物理谱计算。

## 11. 下一步应具体攻什么

继续保持 **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**。本轮与 BDR 合在一起，已能区分：必要荷容量、真实局部相干、完整相位、实际联合准备、以及残余非真空传播。接下来的目标是原始三维空间切片上、包含全部跨界磁面与电中心扇区的实际准备或比较，在 \(\beta\asymp\log(1/a)\) 路径上同时支付：

1. 联合态的真 Perron 相对 Rayleigh 储备，或避免先验真空的实际原生正核证书；不得由单侧数据和小曲率代替。
2. 随增长区域及传播层数的完整误差预算，尤其是 DV2 尚无控制的 \(\beta_0(L)\)；不得交换顺序极限。
3. 固定物理时间下完整中性正交补与七个电中心通道的严格收缩，并在扩大物理体积时保持正质量尺度。

ETD40-PKR 的相对框架与原生正残差、PST20 的完整条件源方差、ETD38-GRAM 的真实 Ward 输运继续作为并行接口。晚到的 ETD41-BCV 还在完整相邻耦合薄条上构造了对数范围试探，并在指定填充树状 Wilson 图上支付了手征源的实际条件方差；其正谱、固定步数与源族限制均保留，未被改写为本轮成果或完整四维结论。**本轮没有产生足以区分 SU(2) 与无质量 Maxwell 的红外收缩估计。** 已闭合的是特定构造与反例的数学环节；非微扰动力学、空间延伸、连续极限和完整物理谱匹配仍待证明。

## 12. 完整交付

- [证明与代码包](etd40-dressed-boundary-20261209/README.md)。
- [最终去重账本](etd40-dressed-boundary-20261209/EVENT-LEDGER.json)。
- [来源读取与适用范围](etd40-dressed-boundary-20261209/SOURCES.md)。
- [并发整合](etd40-dressed-boundary-20261209/CONCURRENT-INTEGRATION.md) 与 [同团队审读](etd40-dressed-boundary-20261209/REVIEW.md)。
- [未支付输入](etd40-dressed-boundary-20261209/OPEN-INPUTS.md)、[执行记录](etd40-dressed-boundary-20261209/CHECK-RECORD.md) 与 [校验文件](etd40-dressed-boundary-20261209/SHA256SUMS)。
