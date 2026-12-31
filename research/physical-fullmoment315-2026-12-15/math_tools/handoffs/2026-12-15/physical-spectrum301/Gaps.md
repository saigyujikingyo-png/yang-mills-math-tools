# 第 301 轮独核　长缝与完整保留臂

核查对象为 [Open.md 的 SC1–4](Open.md)。沿用 [第 292 轮主峰列与限序](../physical-profile292/Traces.md)、[SR4 前的细网](../physical-relay290/Time.md) 和同一份实际原格的整步核。这里固定二幂 \(q\)。结论仍以这些输入为条件。未另证普通全尾 S1、峰的存在或质量隙。

**结论。** SC1–4 的原投影、正性方向和总误差成立。第 2 节给出一条替代证明，\(k\ge2\) 时即便有一缝超过半圈，也可直接使用原缝的 \(D_t,|H_t|,H_t^+\)。第 3 节给出更密的等距网示例，还列出允许扩大峰头时的独立变体。

## 1　名单、符号和常数

以 \(j\) 计一条缝的细弧数，\(t=ja,\ a=s/q,\ n=T/a\)。[B277.2–4](../physical-peakrelay277/BRIDGES.md) 的非负单位列 \(f_i\) 来自四分之一时长的色核，沿用未经额外删号的 \(I_0\)。令 \(P_i=f_i\otimes f_i,\ Q_i=W_a\circ h_i\)。此处
\[
 d_i=\|Q_i-P_i\|_2+\|W_{2a}\circ h_i-P_i\|_2 ,
\]
其中第二核在两倍时长的两个端点上判色。下标 2 表示 HS 范数。由 SR4 前的 \(D\) 界，存在与 \(n,j,k\) 无关的 \(B=B(q)\ge1\)，使
\[
  \sum_{I_0}d_i^2+\sum_{i\notin I_0}\|Q_i\|_2^2\le B.
\]
阈值 \(1/(8k_0)\) 对应 \(2k_0\) 条弧的圈，细圈的阈值即 \(1/(4n)\)。故
\[
 K\subseteq I_a=I(n)\subseteq I(j)
   =\{i\in I_0:4j d_i\le1\},\qquad
 |I_0\setminus I(j)|\le 16Bj^2 .
\]
记 \(D_{ja}=e^{-cja}(W_{ja}-\sum_{i\in I(j)}Q_i^j)\)。增加临时扣除的标签，会缩小剩余事件。圆上任意一条缝若未全报同一 \(I(j)\) 标签，整圈就不可能全报同一 \(K\) 标签。由真路径积分，逐点有
\[
 0\le D_{ua}D_{va}\le D_{(u+v)a}\le U_{(u+v)a},\qquad u,v\ge1,\quad u+v\le n .
\]
这是 \(I(u+v)\subseteq I(u)\cap I(v)\) 的结果。由 \(|D_t f|\le U_t|f|\) 得 \(\|D_t\|_{\rm op}\le1\)。不要求 \(D_t\) 有非负谱。

令 \(F\) 为 \(f_i\) 的列算子，\(S=FF^*\)。[A277.16 第一式](../physical-peakrelay277/README.md) 与 [PI8 的说明](../physical-profile292/Profile.md) 给
\(\|S-W_{1/4}\|_2\le C,\ \|F\|^2=\|S\|_{\rm op}\le C\)。
只用第一式，无须引入动量压缩。把 \(F\) 限于 \(J=I(j)\) 得 \(F_J\)，从而
\[
 \|S-F_JF_J^*\|_2\le \|F\|\sqrt{|I_0\setminus J|}
                    \le4\|F\|j\sqrt B.
\]
对 \(i\in J\) 写 \(Q_i=\rho_i g_i\otimes g_i+Z_i\)。逐点非负给非负首向量，\(\rho_i\ge1-d_i\ge3/4\)。[B277.6](../physical-peakrelay277/BRIDGES.md) 的秩一估计给
\[
 |\rho_i-1|,\ \|Z_i\|_2\le d_i,\qquad
 \|g_i-f_i\|\le\sqrt2\,\|(1-P_i)g_i\|
           \le (4\sqrt2/3)d_i,\qquad
 |\rho_i^j-1|\le e^{1/4}j d_i .
\]
第二式把本征式投至 \(f_i^\perp\)，用到两向量内积非负。若 \(G\) 为 \(g_i\) 的列算子，便有
\(\|G-F_J\|_2\le(4\sqrt2/3)\sqrt B\)，故 \(\|G\|=O_q(1)\)。
在 \(G\operatorname{diag}(\rho_i^j-1)G^*\) 的中间因子取 HS 范数，两侧取算子范数。对 \(j\ge2\)，余项总费 \(\sum_J\|Z_i^j\|_2\le B\)。若 \(j=1\)，直接由标签互斥得到
\(\|W_a-\sum_J Q_i\|_2^2\le B+2|I_0\setminus J|+2B\)。
连同 \(\|W_a-W_{1/4}\|_2=O_q(1)\)，有
\[
 \Big\|W_a-\sum_J Q_i^j\Big\|_2\le C_q(1+j).
\]

为同时记录可变截点，本文局部用 \(\lambda\) 表示截点比例，令 \(0<\lambda\le1/2\)，
\(\Pi_\lambda={\bf1}_{\log y\ge\lambda c},\ H_t=\Pi_\lambda U_t,\ Z_h=\operatorname{Tr}H_T\)。
原 SC1–4 对应 \(\lambda=1/2\)。由 \(V=\sum y(y-1)^2=O(1)\) 得 \(R_\lambda\le V/(\lambda c)^2\)。在 \(e^{-1}\le y<e^{\lambda c}\) 上，\(t\ge1\) 时
\[
  |y^t-y^a|\le C_q\frac{e^{\lambda ct}}{\lambda c}|1-y|.
\]
对 \(y\le1\) 用 \(1-y^t\le t(1-y)\) 和 \(t\le e^{\lambda ct}/(\lambda c)\)。对 \(y>1\) 用 \((e^{tz}-1)/z\) 在 \(z>0\) 单增。低尾 \(\sum_{y<e^{-1}}y^{2a}=O_q(1)\) 也可直接由 \(\|W_a-W_{1/4}\|_2\) 和 \(V\) 辅以固定短时差得到。例如 \(\|W_a-W_1\|_2^2=F(2a)-2F(a+1)+F(2)=O_q(1)\)，而 \(\sum_{y<e^{-1}}y^2=O(V)\)。删去 \(W_a\) 的峰头只付 \(O(\sqrt{R_\lambda})\)。故
\[
 E_t=H_t-D_t=e^{-ct}\Big(\sum_J Q_i^j-(1-\Pi_\lambda)W_t\Big),
 \qquad
 \|E_t\|_2\le C_q\,\frac m\lambda e^{-(1-\lambda)ct}.
 \tag{1}
\]
这里 \(1+j=O_q(1+t)\) 并入右端。对于原截点，先保留两项就得到 SC1 的第一行。由于 \(D_t\ge0\)，\((H_t)_-\le |E_t|\) 逐点成立。

## 2　按差核个数展开，可保留原有超半圈缝

记 \(r=Z_P/Z_h,\ \epsilon_i=\|E_{t_i}\|_2,\ A=\sum_i\epsilon_i\)。设 \(k\ge2\)，各臂均保留完整原场。把 SC2 中的缝分别选为
\[
 L_i\in\{H_{t_i},D_{t_i},|H_{t_i}|,(H_{t_i})_+\},
\]
绝对值与正部均逐点计算。以 \(Z_h\) 作公共分母，所得记录表写作 \(\sigma_L\)。全取 \(H\) 时质量为 1，全取 \(D\) 时 \(0\le \sigma_D\le rP_{\rm 记录}\)。

有以下有限格估计
\[
\begin{aligned}
 \|\sigma_L-\sigma_D\|_1
 &\le \frac1{Z_h}\left[
   \sum_i\epsilon_i\sqrt{\operatorname{Tr}U_{2(T-t_i)}}
   +\prod_i(1+\epsilon_i)-1-A\right]=:\Delta,\\
 \|\sigma_L-P_{\rm 记录}\|_1&\le2(\Delta+|r-1|).
\end{aligned}\tag{2}
\]
证明时在每缝写 \(L_i=D_{t_i}+(L_i-D_{t_i})\)，逐点有 \(|L_i-D_{t_i}|\le |E_{t_i}|\)。对展开的每个非空子集，先逐点取模再积去原臂。其余 \(D\) 都换为 \(U\) 作上界。只含一个差核的项恰由
\(\operatorname{Tr}(|E_{t_i}|U_{T-t_i})\le
\epsilon_i\sqrt{\operatorname{Tr}U_{2(T-t_i)}}\)
上控。至少两个差核的项在其中任取两个用 HS，其余用算子范数。\(\||E_{t_i}|\|_{\rm op}\le\||E_{t_i}|\|_2=\epsilon_i\)，所有 \(U\) 收缩，故这些项合计为乘积展开去掉常数项与一次项的上端。此处不依赖 Schatten 范数对逐元取模单调。最后用全取 \(H\) 得 \(|1-\sigma_D(1)|\le\Delta\)，并用
\(\|P_{\rm 记录}-\sigma_D\|_1\le |1-r|+r-\sigma_D(1)\)
即可得到第二行。若全为非负核且右端趋零，归一化至多另付一次同样误差。

由 A277.9–11 与 SR4，原截点满足
\[
 Z_h\asymp X e^{-cT},\quad Z_h\ge1,\quad
 \operatorname{Tr}U_T/Z_h=O(1),\qquad
 r=1+O(T^2/\sqrt X+X^{-1+o(1)}) .
\]
若 \(\lambda^{-1}\le L^{O(1)}\)，扩大峰头带来的相对质量增加不超过
\(R_\lambda e^{-cT/2}/Z_h=X^{-1/2+o(1)}\)，其中分母可取原峰头质量。这些估计仍成立，\(r\) 的误差统一写作 \(X^{-1/2+o(1)}\)。

对 \(t_i\le T/2\)，式 (2) 一次项除以 \(Z_h\) 后至多 \(C\epsilon_i/\sqrt{Z_h}\)。对唯一可能的 \(t_i>T/2\)，写 \(s_i=T-t_i\)。因 \(k\ge2\)，有 \(s_i\ge t_0:=\min_i t_i\ge1\)。由 \(F(2s_i)\le CX\)（凸性）与 (1)，相应一次项为
\[
 \frac{\epsilon_i e^{-cs_i}\sqrt{F(2s_i)}}{Z_h}
 \le \frac{C_qm}{\lambda\sqrt{Z_h}}e^{-cT/2+\lambda ct_i}
 \le \frac{C_qm}{\lambda\sqrt{Z_h}}e^{-(1-\lambda)cs_i}.
\]
最后一步等价于 \((1/2-\lambda)(2t_i-T)\ge0\)。令
\(B_*=C_q km\lambda^{-1}e^{-(1-\lambda)ct_0}\)，则
\[
 \Delta\le C B_*/\sqrt{Z_h}+(e^{B_*}-1-B_*)/Z_h .
 \tag{3}
\]
因此在原截点 \(\lambda=1/2\) 和 SC4 的条件下，原几何直接给 \(O_q(e^{-\zeta/2}+X^{-1/2+o(1)})\) 的一范误差。还可只对超半圈缝把其一次项中的 \(t_i\) 替换为 \(T-t_i\) 来计算不等距费用。

**单缝与细分。** 唯有一条缝且 \(t\le T/2\) 时，式 (2) 的一次项已经够用。若 \(t>T/2\)，原细圈 \(n=2k_0q\) 是偶数。按 \(\lfloor j/2\rfloor,\lceil j/2\rceil\) 插入一条零臂，均至多 \(n/2\)，充分晚时两段均长于 1。积分掉新中点恰还原 \(H_t\)，对 \(t=T\) 的对角取值也可这样定义。两段新费用给 (2) 的 \(\Delta'\)。把细分的 \(D\) 表投回原记录得 \(\tau\)，有
\[
 0\le \tau\le\sigma_D\le rP_{\rm 记录},
 \quad\|\tau-\sigma_H\|_1\le\Delta',\quad
 \|\sigma_D-\sigma_H\|_1\le2\Delta'+|r-1|.
\]
最后一式用 \(\|\sigma_D-\tau\|_1\le r-\tau(1)\)。单缝逐点取绝对值或正部后，到 \(\sigma_D\) 的距离也不增。仅 \(H\) 使用半群等式，\(D\) 沿用 §1 的单向不等式。若只知一个很短的单缝，则不把它切成短于 1 的两段。

## 3　两种定量选择

设 \(\zeta\to\infty,\ \zeta=o(\log L)\)，臂长满足 \(cb_i\le C\)。把余下弧数在各缝间平均分配，整数余数任意分摊。则 \(x=ct_0=cT/k+O(1)\)，其中向下取整至多另付 \(ca=o(1)\)。

* **原 SC2 逐字保留。** 取 \(k=\lfloor L/(2\log L+\zeta)\rfloor\)，则 \(kme^{-x/2}=O((m/\log L)e^{-\zeta/2})=o(1)\)。若将分母改为 \(4\log L+\zeta\)，误差为 \(o(1/L)\)。这里用的是 \(m\le(\log L)/5\)，所以两个示例都无需改变峰头。
* **允许扩大峰头。** 先定几何，取 \(\lambda=1/x\)，其中 \(x\ge2\)。这将峰头改为 \(\log y\ge1/t_0\)，秩上界变为 \(O(t_0^2)=O(m^2x^2)\)。式 (3) 中 \(B_*=O_q(kmx e^{-x})\)，而 \(kx\le cT\sim L\)。取 \(k=\lfloor L/(\log(Lm)+\zeta)\rfloor\)，则 \(B_*=O_q(e^{-\zeta})\)，可取 \(k\sim L/\log L\)。分母改为 \(2\log L+\log m+\zeta\) 即给 \(o(1/L)\)。这两种选择下 \(\lambda^{-1}=O(\log L)\)。此变体使用新的 \(H_t\) 与 \(Z_h\)，不能把这个间距直接代入原 SC2。若要求秩仍为 \(O(m^2)\)，固定任一 \(0<\lambda<1/2\)，取 \(k=\lfloor(1-\lambda)L/(\log L+\zeta)\rfloor\) 即可。

这些都是充分上界。所有几何、截点与标号依确定参数预置。没有使用样本后挑选几何，也没有得出最小可行间距。

## 4　有限复算

在项目根目录运行

~~~sh
python3 -IB gaps.py
~~~

三态核以整数矩阵
\[
 B=\begin{pmatrix}3041&2&32\\2&3041&32\\32&32&3011\end{pmatrix},
 \qquad W_a=B/3000,\quad U_a=B/3075,\quad n=16
\]
给出。三根为 \(3075,3039,2979\) 除以相应分母。取 \(a=1/4,\ e^{ca}=3075/3000\)，保留前两根。标签仅在相同端点时报告该状态，\(f_i\) 为坐标向量。用精确的 \(d_i\) 定 \(I(j)\)，\(I(6)\) 含三号而 \(I(7)=I(16)=K=\{2\}\)（下标从 0 起）。\(D_{4a}\) 在向量 \((1,-1,0)\) 上二次型为负，\(H_{4a}(0,1)<0\)。该例只检验核与记录的有限代数，未施加 \(F(1)=F(2)\)、SR4 的额外筛选或 Wilson 历史。

共枚举 265,716 条开路径，核对 120 个二段细分、5 组几何的 3,249 个完整记录格及 31 个非空差核子集。带符号表有 1,230 个负格。逐子集用整数平方检查一次与多次差核的上界，另验整圈空号支配和 (2) 的归一误差。此复算不替代渐近证明。
