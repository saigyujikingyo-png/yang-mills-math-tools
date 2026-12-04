# 原 Wilson 局部矩形的代数耦合下界与保面条件热浴

2026-12-04 UTC。一个有理联合秩见证可以给出原 Wilson 矩形族在固定旧面后的平均条件方差下界，耦合代价为明确的 \((1+\beta)^{-p}\)。在原净时间身份适用的同一普通时间真空中，同一常数下界也作用于原物理 \(I-P^b\) 在这些矩形上的能量。几何沿用已有秩计算，增量是将单点见证转成对局部平均的边界一致下界，并控制完整得分成本。

## 1. 变量范围和结论

Wilson 密度相对于链接乘积 Haar 为 \(\exp(\beta A_{\rm W})\)，其中 \(A_{\rm W}=\sum_p \tfrac12\operatorname{Tr}U_p\)，\(\beta\ge0\)。在无限体积的公式中，作用和密度均取只含相关链接的有限条件作用。采用 [MULTI-FIBRE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0f4b09d3bb4370e4fbc6e118e623c6d9ac6c7924/research/frontier-method-distillation-2026-12-03/fusion-1204/MULTI-FIBRE.md) 的活动链接和环行顺序。

- \(A_0\) 是中央时片 \(mn\) 条活动 \(z\) 边，\(d=3mn\)。向量场、积分分部和条件更新仅在这些边上进行。
- \(S_0\) 是所有 \(B_1,\ldots,B_k,R_1,\ldots,R_r\) 依赖的中央空间链接，其中 \(B_i\) 是碰到 \(A_0\) 的 \(k=2mn+m+n\) 个旧半迹，\(R_i\) 是 \(r=d-k\) 个所选矩形半迹。
- 在 \(S_0\) 的顶点图中取生成森林 \(T_0\)，弦集为 \(U_0=S_0\setminus T_0\)。定量非退化的平均可以仅积分 \(U_0\)，固定森林及 \(S_0\) 外全部链接。这个积分比较不用于制作保面更新。

旧信息 \(\mathcal F_0\) 可取全部中央旧面值和 \(A_0\) 外的链接，也可取它的子 \(\sigma\) 代数。令 \(J\) 是按 \(A_0\) 上的正交右乘生成元计算的联合有符号 Jacobian，\(J_*\ne0\) 是原有理见证。设 \(h_\ell\) 为包含链接 \(\ell\) 的 \(B,R\) 环行数，\(H=\sum_{\ell\in U_0}h_\ell\)，\(N=3|U_0|\)，\(M\) 为碰到 \(U_0\) 的 Wilson 基本面数，\(M_A\) 为碰到 \(A_0\) 的 Wilson 基本面数。以下公式适用于各环内链接互异的原几何。

\[
\begin{aligned}
\delta_\beta^2&=(1+3H+30M\beta)^{-1},\\
\mathfrak j_\beta
&=\frac{e^{-2}|J_*|^2\,\delta_\beta^{2H}}
        {2^N\binom{N+H}{H}192^H},\\
L_h&=\sum_{q=1}^h(2q+1)q^2(q+1)^2,\\
\mathfrak g_\beta
&=r\,2^{d-1}\left[6e^2\sum_{\ell\in A_0}L_{h_\ell}(1+h_\ell+6\beta)
                       +2dM_A\beta\right].
\end{aligned}
\tag{1}
\]

**定理。** 对原局部 Gibbs 规格，每一固定弦集外边界满足 \(\mathbb E[J^2\mid\text{全部 }U_0\text{ 外链接}]\ge\mathfrak j_\beta\)。将 \(R\) 当作 \(r\) 列中央观测，得到原 Gibbs 测度下的矩阵界

\[
\mathbb E[(R-\mathbb E[R\mid\mathcal F_0])^*(R-\mathbb E[R\mid\mathcal F_0])]
  \succeq \frac{\mathfrak j_\beta}{\mathfrak g_\beta} I_r.
\tag{2}
\]

在完整得分时间支架和正自伴物理 \(P\) 满足[两频定理](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/075bad7ecf1adbb38c9a92b0b8db938b8d0e5406/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/creative-0026/conditional_response/REVIEW.md)的同一普通时间真空中，对整数 \(b\ge2\) 有

\[
R^*(I-P^b)R\succeq\frac{\mathfrak j_\beta}{\mathfrak g_\beta} I_r .
\tag{3}
\]

这里 \(R^*DR\) 是真空 Hilbert 空间的 Gram 矩阵。局部支架按同样方式嵌入较大空间环面时，常数不随空间体积变化。式 (2) 是平均条件协方差。若固定全部 \(A_0\) 外边为单位，角点活动边的两个外向旧面皆等于该边四元数的实部，两个约束行恒等，\(J\equiv0\)。所以边界一致下界的量词不能搬到仅积分 \(A_0\) 的条件律。

## 2. 规范固定和 Haar 平移平均

每个 Jacobian 行由同一环对活动变量作右乘方向导数得到。一个环中的每一 \(q_\ell\) 或 \(q_\ell^*\) 只出现一次，四元数乘法对各因子线性，故 \(J\) 是各 \(q_\ell\) 齐次次数 \(h_\ell\) 的多重齐次多项式。规范变换保持环迹，并将活动边右乘标架按终点的伴随作用旋转。每个旋转的行列式为 \(+1\)，故 \(J\) 规范不变。

固定 \(U_0\) 外的链接，取各树根的规范变换为单位，沿森林递推使全部 \(T_0\) 边变成单位。变换固定后，对弦链接是 Haar 保持的左右乘。外链接同步变换后仍是固定背景，条件作用仍由碰到弦的 \(M\) 个基本面组成。把旧有理见证独立地按同一森林规范固定，\(J_*\) 的值相同。在此规范下，仅未固定弦变量留在多重齐次表达式中。取边权 \(h_\ell\) 的最大权生成森林可以减小 \(H\)。

略去固定的背景，记 \(w(x)=\exp(\beta A_{\rm W}(x))\)，其中只保留会随 \(U_0\) 改变的面。令 \(Q(u)=(1,u)/\sqrt{1+|u|^2}\) 为单位四元数，对全部弦右乘 \(Q(u_\ell)\)。路径 \(x_\ell Q(tu_\ell)\) 的角度 \(\theta_\ell(t)=\arctan(t|u_\ell|)\) 满足 \(|\theta'_\ell|\le|u_\ell|\) 及 \(|\theta''_\ell|\le |u_\ell|^2\)。单因子一阶范数 \(\le |u_\ell|\)，二阶范数 \(\le2|u_\ell|^2\)，逆边也满足。若 \(u\in[-\delta_\beta,\delta_\beta]^N\)，每个基本面的二阶导数不超过 \(60\delta_\beta^2\)，来自最多四个因子的 \((\sum_\ell |u_\ell|)^2+\sum_\ell |u_\ell|^2\)。

对每个 \(x\)，选择正交域 \(O_x\)，令每个坐标的符号与 \(A_{\rm W}\) 在 \(u=0\) 的相应导数同号，零导数任取正。则 \(t=0\) 的方向导数非负。Taylor 余项与 (1) 给

\[
w(xQ(u))\ge e^{-1} w(x)\quad(u\in O_x).
\tag{4}
\]

设 \(P_x(u)=J((x_\ell(1,u_\ell))_{\ell\in U_0})\) 是未归一化代入后的多项式。将已规范固定的见证四元数写为 \(x_\ell(a_\ell,v_\ell)\)。多重齐次把 \(P_x\) 中每个 \(u_\ell^{\alpha_\ell}\) 补回为 \(a_\ell^{h_\ell-|\alpha_\ell|}v_\ell^{\alpha_\ell}\)。全部坐标绝对值不超过 1，故任意中心 \(x\) 都满足 \(|J_*|\le\|\operatorname{coef}P_x\|_1\)。将 \(O_x\) 缩放至 \([0,1]^N\)，得到 \(q_x(t)=P_x(s_x\odot\delta_\beta t)\)。

在 \([0,1]\) 上取正交归一的移位 Legendre 多项式 \(\mathcal L_q(t)=\sqrt{2q+1}P_q(2t-1)\)。由 Rodrigues 公式，未归一移位多项式的 \(t^j\) 系数为 \((-1)^{q-j}\binom qj\binom{q+j}j\)。相关标准归一和 Rodrigues 公式见 [DLMF 表 18.3.1](https://dlmf.nist.gov/18.3#T1) 与 [DLMF 式 18.5.5](https://dlmf.nist.gov/18.5.E5)。其系数 \(\ell^1\) 范数不超过 \(8^q\)，且 \(2q+1\le3^q\)。将 \(q_x\) 展开到总次数 \(H\) 的正交归一张量基，先逐项估计系数范数，再用 Cauchy–Schwarz，得到

\[
|J_*|\le\delta_\beta^{-H}\binom{N+H}{H}^{1/2}(8\sqrt3)^H
                 \|q_x\|_{L^2([0,1]^N)} .
\tag{5}
\]

单位化后的 \(J(xQ(u))^2\) 等于 \(P_x(u)^2/\prod_\ell(1+|u_\ell|^2)^{h_\ell}\)，分母 \(\le e^{3H\delta_\beta^2}\le e\)。所以每个 \(x\) 在 \(O_x\) 的归一平均上有 \(J(xQ(u))^2\) 的下界 \(e^{-1}|J_*|^2\delta_\beta^{2H}/[\binom{N+H}{H}192^H]\)。

令 \(du_\delta\) 为整个小正方体上的归一均匀测度。每个固定 \(u\) 的右平移保持 Haar，故对任意冻结边界

\[
\begin{aligned}
\int w(y)J(y)^2\,dy
 &=\int\!\int w(xQ(u))J(xQ(u))^2\,dx\,du_\delta\\
 &\ge e^{-1}\int w(x)\int_{O_x}J(xQ(u))^2\,du_\delta\,dx\\
 &\ge\mathfrak j_\beta\int w(x)\,dx.
\end{aligned}
\tag{6}
\]

\(O_x\) 占归一小正方体质量 \(2^{-N}\)。先用整个正方体的 Haar 平移身份，再逐中心限制到正向正交域，可以使用统一二阶界，并消去小邻域原体积带来的 \(\delta_\beta^N\) 幂。

## 3. 同一 Wilson 权下的加权端点导数界

固定一条活动链接 \(\ell\) 外的全部链接，允许冻结背景退化。令 \(f=J\) 作为该边四元数的齐次次数为 \(h=h_\ell\)。取右乘生成元 \(X\) 及相应虚单位 \(e_a\)。从任意中心 \(x\) 沿 \(x(1+te_a)/\sqrt{1+t^2}\) 平移，只改变最多六张 Wilson 基本面。取 \(\eta=(1+h+6\beta)^{-1/2}\)，按局部一阶作用导数从 \([0,\eta]\)、\([-\eta,0]\) 中选择符号 \(\sigma_x\) 向上者。每张面在路径 \(s\mapsto x(1+s te_a)/\sqrt{1+s^2t^2}\) 上的二阶导数上端为 \(2t^2\)。因此在所选半区，对全部冻结背景均有

\[
w\!\left(x\frac{1+te_a}{\sqrt{1+t^2}}\right)\ge e^{-1}w(x).
\]

令 \(p_x(s)=f(x(1+\sigma_x\eta s e_a))\) 为未归一化代入后的多项式，\(s\in[0,1]\)。其次数至多 \(h\)，且 \(p_x'(0)=\sigma_x\eta Xf(x)\)。上节系数公式给 \(|\mathcal L_q'(0)|=\sqrt{2q+1}\,q(q+1)\)。正交展开及 Cauchy–Schwarz 给

\[
|Xf(x)|^2\le\eta^{-2}L_h\int_0^1|p_x(s)|^2 ds
 \le e\,\eta^{-2}L_h\int_0^1\left|f\!\left(
             x\frac{1+\sigma_x\eta s e_a}{\sqrt{1+\eta^2s^2}}\right)\right|^2ds .
\tag{7}
\]

后一不等式只用 \((1+\eta^2)^h\le e\)。将 (7) 乘以 \(w(x)\)，用所选半区上的权比较，以 \(e\,w(\text{平移点})\) 作上界。再将所选半区扩到全区 \([-\eta,\eta]\)，被积函数非负，原 \(1/\eta\) 归一系数变为全区归一均匀质量的两倍。逐固定 \(t\) 使用 Haar 平移，再除条件归一化，得到

\[
\mathbb E[(XJ)^2\mid\ell\text{ 外}]
 \le 2e^2(1+h+6\beta)L_h\,\mathbb E[J^2\mid\ell\text{ 外}].
\tag{8}
\]

若该冻结背景下 \(J\equiv0\)，两边同为零。对三条生成元、所有活动链接求和并解开条件，即得 (1) 所需的 \(\mathbb E|\nabla_{A_0}J|^2\) 上端。

## 4. 完整得分的精确成本抵消和原时间能量

使用右标架的体积形式定义余因子场 \(V_i\)，即删去第 \(i\) 个 \(dR\) 的楔积同体积形式缩并，并吸收顺序符号使 \(V_iR_j=\delta_{ij}J\)。\(V_i\) 光滑，保 Haar 且消去全部旧面。为避免有符号 \(J\) 的响应相消，取 \(a_i=JV_i\)。其完整得分为

\[
S_i=-\rho^{-1}\operatorname{div}_{\rm Haar}(\rho a_i)
    =-(V_iJ+\beta J V_i A_{\rm W}).
\]

得分包括散度 \(V_iJ\) 和两侧时间力。中央磁面力由 \(V_iB_q=0\) 逐点消去。对任意实系数列 \(c\)，记 \(V_c=\sum_i c_iV_i\)、\(S_c=\sum_i c_iS_i\)。先固定 \(A_0\) 外背景，再根据保 Haar 场的分部积分，有精确恒等式

\[
\mathbb E[S_c^2]=\mathbb E[(V_cJ)^2-\beta J^2 V_c^2 A_{\rm W}] .
\tag{9}
\]

平方交叉项 \(\beta\mathbb E[V_c(J^2)\,V_c A_{\rm W}]\) 等于 \(-\beta\mathbb E[J^2 V_c^2 A_{\rm W}]-\beta^2\mathbb E[J^2(V_c A_{\rm W})^2]\)，恰好抵消显式的力平方。等式对冻结背景的正 Wilson 条件律成立，之后可解开条件。

每个 \(B,R\) 环最多两条活动边，故右梯度范数 \(\le\sqrt2\)，沿单位右标架常系数方向的梯度导数范数 \(\le2\)。后者来自每个梯度块对至多两条活动边求导，单块上界 \(\sqrt2\) 后取块平方和。余因子楔积使 \(\|V_i\|\le 2^{(d-1)/2}\)，其右标架系数方向导数范数不超过 \((d-1)\sqrt2\,2^{(d-1)/2}\)。每张受影响 Wilson 面也至多两条活动边，故 \(\|\nabla_{A_0}A_{\rm W}\|\le\sqrt2 M_A\)，右标架常系数二阶导数的算子范数 \(\le2M_A\)。两部分合并得

\[
|V_c^2 A_{\rm W}|\le 2dM_A r\,2^{d-1}|c|^2 .
\]

将 (8) 和此上端代入 (9)。若 \(\kappa=\mathbb E[J^2]\)，完整 Gram 满足 \(C=\mathbb E[S^*S]\preceq\mathfrak g_\beta\kappa I_r\)。同一个分部积分给

\[
\mathbb E[S\mid\mathcal F_0]=0,\qquad \mathbb E[S_iR_j]=\delta_{ij}\kappa .
\tag{10}
\]

先对光滑旧函数使用保面，再以有界函数逼近其生成的条件信息。\(A_0\) 外的背景同时固定。式 (2) 由联合 Gram 和 \(\kappa\ge\mathfrak j_\beta\) 得到。另一方面 \(Y=\mathbb E[S\mid X_0]\) 与 \(R\) 的响应同为 \(\kappa I_r\)。完整 \(S\) 的空间支架有限，时间支架为前、中、后三片。分部积分给非中央帧响应为零及间距至少 2 的得分交叉项为零。在两频定理的物理路径条件下，\(Y^*(I-P^b)^{-1}Y\preceq (1-1/b)Y^*Y+C/b\preceq C\)，同一个 Gram 对偶给出 (3)。

## 5. 拒绝率为零的保面条件核

固定 \(A_0\) 外全部背景，在某个经验证的联合正则坐标图 \(D\) 上，\(F=(B,R)\) 将 \(D\) 双射到开直积 \(I_B\times I_R\)。写 \(x(b,u)=F^{-1}(b,u)\)，条件 Haar/Wilson 权在图内为

\[
m(b,u)=\frac{\rho(x(b,u))}{|J(x(b,u))|}.
\]

对 \(x\in D\)，保持 \(b\)，从 \(m(b,\cdot)\) 的归一条件律重抽 \(u\)。对图外点使用恒等核。因 \(D\) 是两边共同的事件，图内热浴与图外恒等的直和对原律可逆。代价是局部反解和条件积分。若图内各坐标长度为 \(\ell_i\)，且 \(0<m_{\min}\le m(b,u)\le m_{\max}\)，对每个实系数 \(c\) 有

\[
\operatorname{Var}(c\cdot u\mid b,D)\ge
    \frac{m_{\min}}{m_{\max}}\sum_i c_i^2\ell_i^2/12.
\]

先固定任意均值候选，以均匀直积律平方误差作下界，再对候选取最小。这一界乘图的原概率可以下界辅助核对 \(R\) 的 Dirichlet 形式。也可以固定 \(u_{-i}\)，将剩下一坐标的条件 CDF \(F_i\) 共轭标准反射 \(t\mapsto1-t\)。对合 \(F_i^{-1}(1-F_i(u_i))\) 精确保条件律，可作无拒绝步，CDF 已吸收密度与 Jacobian。单图若用于规范不变物理目标，需随外背景协变选图或作规范平均。

若能枚举该冻结背景下的全部正则反解，可把图内公式放宽到全纤维。对几乎所有固定背景，联合 \(J\) 在 \(A_0\) 的解析非零性由 Haar 零集与 Fubini 得到，因此正则点覆盖原律几乎处处。对正则联合值 \((b,u)\)，预像离散而紧，因而有限。给定 \(b\)，对 \(u\) 和各个解 \(x\) 的联合权为 \(\rho(x)/|J(x)|\,du\)。该权来自联合映射的换元，Sard 定理除去临界联合值。全纤维热浴允许跨分量跳跃，并由原 Haar Wilson 条件律得到规范等变性。一个联合图、一个连续流或只列出部分解时，覆盖限于各自指定的区域。

在 \(\mathbb T^2\) 取旧值 \(B(\theta,\phi)=\cos\theta\)、Haar 密度 \(1+\tfrac12\sin\theta\) 和目标 \(g=\sin\theta\)。给定 \(B=3/5\) 时，纤维有两条圆，\(\sin\theta=\pm4/5\)。coarea 给权 \(7/10,3/10\)。单分量保面流对 \(g\) 的响应为零，全纤维条件热浴的 Dirichlet 值恰为 \(336/625\)。等权抽分支会改写条件律。

## 6. 独立重放与可证伪检查

[check.py](check.py) 从原种子生成器重建有理四元数，用整数行和精确行列式求四个 \(J_*\)，核两素数残数、环邻接计数、最大权生成森林、Legendre 系数和两分支例子的有理值。[results.json](results.json) 含全部有理见证和数量级。末列的十进对数为四舍五入输出，公式 (1) 给确切常数。

|原块|支架链接|弦链接|触弦 Wilson 面 \(M\)|弦次数 \(H\)|\(\log_{10}\lvert J_*\rvert\)|\(\beta=4\) 时 \(\log_{10}(\mathfrak j_\beta/\mathfrak g_\beta)\)|
|---|---:|---:|---:|---:|---:|---:|
|2×3|53|20|103|20|−15.8562|−209.5604|
|3×3|75|30|149|32|−25.2089|−333.2829|
|3×4|97|40|196|44|−34.6217|−458.8027|
|4×4|121|52|250|62|−42.6700|−631.2703|

原秩点、森林、配对 Haar 平移或力平方抵消各自可独立验证。可以在固定时间背景的原有限块核对加权恒等式 (9)，以识别遗漏 \(V_iJ\) 或一侧时间力的实现。对短空间盒需另查环是否折叠。实际求全纤维条件积分时需验证反解枚举，局部热浴则可用一个经认证的图并保留图外恒等。

下界的主要增量在于有限的耦合幂，实际数值很小。式 (2) 和 (3) 的列是固定局部矩形半迹，零动量 Ward 源仍须支付空间归一和相应几何见证，\(P^jv\) 仍须支付真实响应和共同物理尺度下端。辅助核的谱与原物理 \(P\) 分属不同算子。实际复算只使用有限有理几何，未运行 Wilson 生产链、纤维 ODE 或条件取样。
