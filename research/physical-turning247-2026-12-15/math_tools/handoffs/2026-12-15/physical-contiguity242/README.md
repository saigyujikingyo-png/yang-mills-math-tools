# 第 242 轮　把长圆上的局部小概率带回固定圆

2026-12-27，式号 LCT。[有限复算](check.py) · [Lean 引理](Audit.lean) · [开段 BU6–8](../physical-bulk201/README.md) · [墙标记 EA2–6](../physical-arms204/README.md) · [既有的双向比较 EV §5](../physical-reflect209/README.md) · [分量内严格正性 CLR §3.2](../physical-column241/README.md)。

**结论。** 固定横周 \(T\)，读数沿 \(x\) 只用一段宽至多 \(d<T\) 的原场，允许读端墙、绕满其余方向、用私币。把同一段放进更长的普通圆 \(L\)。若其事件在长圆上的概率随 \(L\) 趋零，在固定圆上给任意一个非零首分量标记后也趋零。先在真圆上筛选一次，就能用同一份次概率、同一常数比较所有这样的位置和读数。比较对整段的测度成立。

**全圆的确切余量。** 在同一物理提取上，只假设长圆概率趋零时，短圆无条件概率能留下的最大值正是 [SEC4](../physical-sectors238/README.md) 的 \(1-p(T)\)。仅看一堵真墙即可达到。若长圆概率为 \(o(e^{-aL})\)，则沿 \(x\) 最低能量不超过 \(a\) 的所有分量都能覆盖，余量仍有精确公式。其余分量可有正能量底。本文没有判定原 Wilson 合取上 \(1-p(T)\) 是否为零。

**长度也可变化。** 在同一横截形上，只要两圆所留补弧都不短于固定 \(c>0\)，LCT39 对每个首分量给共同的消失模数。若 \(T\to\infty\) 或 \(L/T\) 有界，未标记律也可直接传递。LCT28–31 给不依墙分布的热迹误差。LCT40 用墙分布的两尾。若需精确系数，LCT25a–c、43a–b 只用两端墙即可求出给定长圆预算时最坏的短圆概率。

## 1　同一段原场和同一份次概率

沿 [SEC1–5](../physical-sectors238/README.md)、[THN1](../physical-thinning240/README.md) 的物理合取。四维各向同性基本表示 \(SU(2)\) Wilson 普通圆，正键用概率 Haar，反向取逆，正面各乘一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。真时间键全积，保留点规、普通 Gauss 全迹、动量、通量及全部整数重数。沿同一裸史、指定支撑相、共同体积减法和普通全尾 S1，取标准空间 \((4,8,32)\) 单位热长热秩有界、DAP10 正峰及各指定首分量 [BU28](../physical-bulk201/README.md) 固定单片开窗信号消失的共同提取。以下换长只需该提取的横向正传递、固定正长迹上界及首簇结构。

\[
     (t,x,y,z)=(4,R,8,32),\qquad R=T\ \text{或}\ L\ge T,\qquad
     0<d<T,\quad T\ge4.
     \tag{LCT1}
\]
单位 \(u_m=2^m u_0\) 含 \(k\) 个原步，先用整数周长。记 \(P_{R,k}\) 为实得整圆律。先定 \(T,d\)、有限个 \(L\)、全部物理布局和正余量，在共同充分晚外盒及其中充分细的相容格读原二重限，再增层号，记 \(*\)。沿 SEC7 可用保留次序的共同细化读全部有界坐标，含各固定长度的物理谱。比较只在同一个提取上作出。EA4 的标记截断 \(\epsilon\downarrow0\) 放在 \(*\) 之后，合记 \({\rm v}\)。附加的固定物理短时 \(h>0\) 可在这些极限后送零。再令 \(L\to\infty\)，\(T\) 始终固定。没有给 \(L=L(k)\) 的结论。

段 \(I\) 含两道完整的 \(x\) 端墙及内部，墙取 \(t,y,z\) 键，法向键只取两端均在该提升段内的键。记 \(P^I\) 为该段边缘。在长圆上放置同一提升段，用平移把坐标认齐。读数 \(0\le F_k\le1\) 可逐格、逐 \(L,h\) 改变，但两圆必须用同一个函数。将读数后的任何共同随机核一并施于两边也成立，故允许任意私币。这包括给实得本段资料后按预定规则抽签。逐圆另改读数中的分母、改用各圆自己的条件核需单独比较。

记 \(J_\epsilon\) 为 \(x=0\) 的 EA4 标记，\(r\) 个非零标记的质量为 \(p_\nu(T)>0\)，总和 \(p(T)\)。给任意 \(\eta>0\)，存在 \(C<\infty,L_0\ge T\) 和原格上互斥的事件 \(G_{\nu,k}\)，使
\[
 \begin{split}
 &G_{\nu,k}\subset\{J_\epsilon=\nu\}\quad
       (0<\epsilon\le\epsilon_0),\qquad
 \liminf_*\sum_{\nu=1}^r P_{T,k}(G_{\nu,k})\ge p(T)-\eta,\\
 &\Lambda_{\nu,k}=1_{G_{\nu,k}}P_{T,k},\qquad
 \boxed{\displaystyle
     \sum_{\nu=1}^r \Lambda_{\nu,k}^{I}\ \le\ C P_{L,k}^{I}
            \quad (|I|\le d,\ L\ge L_0).}
 \end{split}                                                     \tag{LCT2}
\]
最后一行是对任何预定有限长度菜单，在该提取上充分晚、充分细格的**测度不等式**。事件和常数不依 \(L,h\)、段的位置、次数或读法，开始适用的格可依所定的最大 \(L\)。§4 还可把 \(L_0\) 降至 \(T\)。固定格上每个合规段使用同一批整圆样本。若多个读数一起落在一段内，整张联合报告都可代入。各自合规而合起来绕满全周的报告只得到各投影的同时支配。

于是对同一段上的任意 \(F_k\)，有
\[
 \begin{split}
 \limsup_{\rm v} E_{T,k}[1_{\{J_\epsilon\ne0\}} F_k]
       &\le \eta+C\limsup_* E_{L,k} F_k,\\
 \limsup_{\rm v} E_{T,k}[ F_k\mid J_\epsilon=\nu]
       &\le \frac{\eta+C\limsup_* E_{L,k} F_k}{p_\nu(T)} .
 \end{split}                                                     \tag{LCT3}
\]
直接将标记并与所筛子集之差按质量计一次。允许再对 \(h\downarrow0\) 取上限、对读数族取上确界，也可先在每格选近优者。故
\[
 \boxed{\quad
 \lim_{L\to\infty}\limsup_{h\downarrow0}\limsup_* E_{L,k} F_{L,h,k}=0
 \ \Longrightarrow\
 \lim_{L\to\infty}\limsup_{h\downarrow0}\limsup_{\rm v}
          E_{T,k}[F_{L,h,k}\mid J_\epsilon=\nu]=0 .
 \quad}                                                          \tag{LCT4}
\]
没有 \(h\) 时删去相应极限即可。若短圆读数与 \(L\) 无关，左边只需沿任意无界长度列成立，右边的短圆结论不再带 \(L\)。无需给标记后的短圆建立随 \(h\) 的连续模。

**先看已有的短证。** [BU6、8](../physical-bulk201/README.md) 在该段上使长圆与各首列开段律 \(Q_{\nu,k}\) 的等权混合相差至多 \(Ce^{-c(L-d-1)}+o_*(1)\)（TV）。故每份开段小概率均可从长圆取回。EV §5 及 [DFK16 的证明](../physical-forks224/README.md) 在固定圆上比较开段与两端同标记的事件。截断补弧的一段固定正长热谱，有限列在两端各受固定倍首列控制，余项付迹尾，最后用 EA6。这已给 LCT4。下文直接比较两只真圆，消去测度支配式里的加法误差，并确定能留下的全圆质量。

## 2　从首分量到全部有热权的分量

沿 \(x\) 记首根归一的真整步核为 \(B_{s,k}\)，按正根写实正交谱列 \(\phi_{i,k}\)、能量 \(w_{i,k}\ge0\)。墙底为积 Haar \(du\)，保留所有段内原键的路径核为 \(\mathsf T_{b,k}\)。传递与谱只依横截形 \((4,8,32)\)，两只圆共用。写
\[
 \begin{split}
 Z_{R,k}&=\operatorname{Tr}B_{R,k},\qquad
 P_{R,k}^{[b]}(du\,d\omega\,dv)=
 Z_{R,k}^{-1}\mathsf T_{b,k}(u,d\omega,v)B_{R-b,k}(v,u)\,du\,dv,\\
 P_{R,k}^{X}(du)&=Z_{R,k}^{-1}B_{R,k}(u,u)\,du .
 \end{split}                                                     \tag{LCT5}
\]
\(X\) 是一堵完整墙。端墙纯切面在两段各取半权。式中所有长度均取相容整步，\(\omega\) 包括各法向键。两边保留同一段时，唯一改变的是补弧和整迹。

用 [AX64–65](../physical-axes202/README.md) 的实 \(L^2\) 极限。记 \(w_i=\lim_*w_{i,k}\)，物理空间由 \(w_i<\infty\) 的全部列闭张成，\(B_s\) 在其正交补为零。任意固定 \(s>0\) 的迹 \(Z_s\) 有界，且
\[
       \sum_{i>n}e^{-s w_{i,k}}\le Z_{s/2,k}^{\,2}/(n+1).
                                                                    \tag{LCT6}
\]
直接用单调性压住一个半长因子。非整步的半长只在谱尾估计用，可再缩短至固定正长。因此物理能量在任一有界区间内只有有限根。保持正锥用真整步原核，所有谱乘积均可先截固定根数再取限。

### 2.1　按剩余空间的最低能量依次分解

首批取 BU7 的不交非负单位列 \(\xi_\nu\)。其余依次取非负单位列 \(\xi_\alpha\)，相应最低能量记作 \(\lambda_\alpha\)。在原 \(L^2\) 极限空间定义
\[
 \mathcal B_\alpha=
 \overline{\{f: |f|\le M\xi_\alpha\text{ 对某有限 }M\}},\qquad
 \Pi_\alpha=\operatorname{Proj}_{\mathcal B_\alpha}.
                                                                    \tag{LCT7}
\]
每个 \(\mathcal B_\alpha\) 是序理想，即同时容纳绝对值不超过其成员绝对值的向量。正交补由 \(\langle |f|,\xi_\alpha\rangle=0\) 刻画。由 AX65 的截断证明，两空间均保持绝对值和逐格一致有界的墙乘子，投影保正。由
\(|B_s f|\le B_s|f|,\ B_s\xi_\alpha=e^{-s\lambda_\alpha}\xi_\alpha\)
及自伴性，\(B_s\) 与 \(\Pi_\alpha\) 交换。因而物理空间也被 \(\Pi_\alpha\) 保持。

具体在尚余的正交补内，若 \(B_1\) 非零，取其最大根 \(e^{-\lambda}\)。该根投影是 \(e^{n\lambda}B_n\) 限在补空间再按零延拓的算子范数极限，保正且有限秩。按 BU7 的不交正基论证，取一组不交非负正交单位列。也可看出此本征空间对绝对值封闭，因 \(B_1|f|\ge e^{-\lambda}|f|\) 且其范数至多 \(e^{-\lambda}\|f\|\)。将这组列各自的 LCT7 空间划去。其余同根列与本列不交，所以每个所划空间内最低能量都只有一份。重复此法即可。每个能量上端以下所需步数有限，所有正物理热根都被计入。零热空间无须分配。这里零能组恰为 EA2 的 \(r\) 个原标记，其余组是为换长另取的分量，不作支撑相解释。

令
\[
   p_\alpha(R)=\frac{\operatorname{Tr}(\Pi_\alpha B_R)}{Z_R},
   \qquad
   p_{>a}(R)=\sum_{\lambda_\alpha>a}p_\alpha(R),\qquad
   p_{>0}(T)=1-p(T).
                                                                    \tag{LCT8}
\]
每个 \(p_\alpha(R)\ge e^{-\lambda_\alpha R}/Z_R\)。同一空间中的激发列都归其底能量计，故 \(p_{>a}\) 不超过直接截去能量 \(a\) 后的热尾。

### 2.2　墙上的实际事件

给固定 \(0<c<1\)，用 \(c_k=\lfloor ck\rfloor/k\)。取 \(\xi_{\alpha,k}\) 的非负单位代表，首批仍用 BU7。有限组其余列可按对应能级的有限线性组合取正部再归一。记
\[
 H_{\alpha,\tau,k}(u)
    =1_{\{\xi_{\alpha,k}(u)>0,\ \xi_{\alpha,k}(u)^2
                       \ge\tau B_{c_k,k}(u,u)\}},\qquad \tau>0 .
                                                                    \tag{LCT9}
\]
与 EA4 相比，这里直接用**未归一**的短热长对角。因为
\(B_{c_k,k}(u,u)\ge B_{1,k}(u,u)\ge B_{1,k}(u,u)/Z_{1,k}\)，
首批 \(H_{\nu,\tau,k}=1\) 蕴含 EA4 在同墙、任何 \(\epsilon\le\tau\) 时给 \(\nu\)。

对任何保留列，在 \(H=1\) 处有
\[
 |\phi_{i,k}|\le e^{c_k w_{i,k}/2}\tau^{-1/2}\xi_{\alpha,k},
 \qquad \|(1-H)\xi_{\alpha,k}\|_2^2\le\tau Z_{c_k,k}.
                                                                    \tag{LCT10}
\]
首式取短核对角一项，次式在不合格处积分。固定 \(\tau\)，极限乘子 \(H\) 使 \(H\phi_i\in\mathcal B_\alpha\)，故 \(H\phi_i=H\Pi_\alpha\phi_i\)。在 LCT7 的稠密受控向量上用次式，再由收缩放开，即有
\[
          \lim_{\tau\downarrow0}\lim_* H_{\alpha,\tau,k}\phi_{i,k}
                     =\Pi_\alpha\phi_i
             \quad\text{按极限二范数}.
                                                                    \tag{LCT11}
\]
不要求原格上每条列都受一致倍首列控制。

在 \(R\) 圆任一墙上，标记概率趋 \(p_\alpha(R)\)。在两道相隔 \(s,R-s>0\) 的墙上，一处合格而另一处不合格的概率趋零。确实由 LCT6、11，
\[
 Z_{R,k}^{-1}\operatorname{Tr}(H B_{s,k}(1-H)B_{R-s,k})
       \longrightarrow
 Z_R^{-1}\operatorname{Tr}(\Pi_\alpha B_s(1-\Pi_\alpha)B_{R-s})=0 .
                                                                    \tag{LCT12}
\]
先读 \(*\)，再送 \(\tau\downarrow0\)。在有限组内按固定次序将冲突墙分给第一位即可，因固定 \(\tau\) 时任两组交叠概率至多
\(\tau^{-1}\int\xi_{\alpha,k}\xi_{\beta,k}\,du=o_*(1)\)，
由 LCT5、9 及正交性。该交叠处任一保留列的平方积分也至多为其墙概率乘 \(Z_{R,k}e^{R w_{i,k}}\)，故不影响 LCT11。以下 \(H\) 指已消除冲突的版本，首批优先。

## 3　一次筛墙，直接比较两只真圆

固定 \(a\ge0\)，只取有限组 \(\mathcal A=\{\alpha:\lambda_\alpha\le a\}\)。取整数 \(M\) 使 \(2T/M<T-d\)。在 \(T\) 圆用
\[
   x_j=\lfloor jTk/M\rfloor,\qquad j=0,\ldots,M,\qquad
   I_j=[x_{j+1},x_j+Tk],\qquad b_{j,k}=T-(x_{j+1}-x_j)/k
                                                                    \tag{LCT13}
\]
作 \(M\) 段，\(x_M\) 与 \(x_0\) 为同一堵墙。每个短段的补弧都能容纳一整个相邻网点区间 \([x_j,x_{j+1}]\)，故短段落在某个 \(I_j\) 中。这里仍有固定正余量，容许端点取整。选 \(0<c<\min(1,T/M)\)，则两圆所有 \(I_j\) 的补弧都长于 \(c_k\)。这是本节唯一要先定的空间网，与短时 \(h\) 及实际读数的数目无关。

### 3.1　把低列的误差从积分改为逐墙控制

固定 \(\alpha\)，略写 \(\lambda=\lambda_\alpha,\ \xi=\xi_\alpha\)。取
\[
   D_\lambda=\{i:w_i\le\lambda\},\quad
   z_i=\langle\phi_i,\xi\rangle\quad(i\in D_\lambda),\qquad
   \|z\|=1,\quad z_i=0\ (w_i<\lambda).
                                                                    \tag{LCT14}
\]
在 \(\mathcal B_\alpha\) 内，能量不超过 \(\lambda\) 的空间只有 \(\mathbb R\xi\)。故在固定 \(\tau\) 下，由 LCT10 后的投影恒等式，
\[
 \begin{split}
   E_{\alpha,k}
     &=\int H_{\alpha,\tau,k}(u)
             \sum_{i\in D_\lambda}
               |\phi_{i,k}(u)-z_i\xi_{\alpha,k}(u)|^2\,du=o_*(1),\\
   \delta_{\alpha,k}&=(E_{\alpha,k}+k^{-4})^{1/4},\\
   D_{\alpha,k}
     &=\left\{H_{\alpha,\tau,k}=1,\quad
       \left\|\big(\phi_{i,k}/\xi_{\alpha,k}\big)_{i\in D_\lambda}
                       -z\right\|\le\delta_{\alpha,k}\right\}.
 \end{split}                                                       \tag{LCT15}
\]
在 \(H=1\) 上 \(P_{R,k}^X\) 的密度至多 \(\xi_{\alpha,k}^2/\tau\)，所以再删掉的墙质量至多 \(E_{\alpha,k}/(\tau\delta_{\alpha,k}^2)=o_*(1)\)。令
\[
  G_{\alpha,k}=\bigcap_{j=0}^{M-1}
                   \{X_{x_j}\in D_{\alpha,k}\},\qquad
  \Lambda_{\alpha,k}=1_{G_{\alpha,k}}P_{T,k}.
                                                                    \tag{LCT16}
\]
\(X_{x_j}\) 表第 \(x_j\) 步的墙。由 LCT12 和固定 \(M\) 的并界，
\[
   \lim_{\tau\downarrow0}\lim_* P_{T,k}(G_{\alpha,k})
        =p_\alpha(T),\qquad G_{\alpha,k}\cap G_{\beta,k}=\varnothing
        \quad(\alpha\ne\beta).
                                                                    \tag{LCT17}
\]
给 \(\eta>0\) 后一次取定充分小的 \(\tau\)，使所取各分量合计损失小于 \(\eta\)。不再随 \(L\) 另筛。

### 3.2　长补弧逐点下端

固定一段 \(I_j\)，简记 \(b=b_{j,k},\ \ell=L-b,\ \delta=\delta_{\alpha,k}\)。在 \(u,v\in D_{\alpha,k}\) 上把 \(B_{\ell,k}(u,v)\) 除以 \(\xi_{\alpha,k}(u)\xi_{\alpha,k}(v)\)。对 \(D_\lambda\) 中的项，用 LCT15 的两个向量 \(z+e,z+f\)，\(\|e\|,\|f\|\le\delta\)。先把两向量换成 \(z\)，未放大的对角权至多一，误差至多 \(2\delta+\delta^2\)。再用 LCT14。对余项，取 \(g_\alpha>0\) 使 \(i\notin D_\lambda\) 时 \(w_{i,k}\ge\lambda+g_\alpha\) 最终成立。LCT6 的局部有限性和能量排序保证可取。按短核对角作 Cauchy 有
\[
 \left|\sum_{i\notin D_\lambda}
      e^{-\ell w_{i,k}}\phi_{i,k}(u)\phi_{i,k}(v)\right|
 \le e^{-(\ell-c_k)(\lambda+g_\alpha)}
          \sqrt{B_{c_k,k}(u,u)B_{c_k,k}(v,v)} .
                                                                    \tag{LCT18}
\]
在每格上可用正核的谱平方和，或沿更短整步各分一截再取行内积。只需相对墙底几乎处处。将两部分相加并用 LCT9，
\[
 \begin{split}
 \left|\frac{e^{\lambda\ell} B_{\ell,k}(u,v)}
                   {\xi_{\alpha,k}(u)\xi_{\alpha,k}(v)}-1\right|
 &\le e^{\lambda\ell}(2\delta+\delta^2)
      +\max_{w_i=\lambda}|e^{-\ell(w_{i,k}-\lambda)}-1|\\
 &\qquad+\tau^{-1} e^{\lambda c_k-g_\alpha(\ell-c_k)} .
 \end{split}                                                       \tag{LCT19}
\]
最后一项在所有 \(L\ge L_0\) 一致小于 \(1/4\)，只需由 \(T,c,\tau\) 和所取有限分量先选 \(L_0\)。前两项对任意预定有限长度菜单最终合计小于 \(1/4\)。尤其 \(e^{\lambda\ell}\) 可以很大，必须先定物理长度再读原限。于是同一批端点有
\[
 \begin{split}
   B_{L-b,k}(u,v)&\ge\tfrac12 e^{-\lambda(L-b)}
                             \xi_{\alpha,k}(u)\xi_{\alpha,k}(v),\\
   B_{T-b,k}(u,v)&\le \sqrt{B_{c_k,k}(u,u)B_{c_k,k}(v,v)}
                     \le \tau^{-1}\xi_{\alpha,k}(u)\xi_{\alpha,k}(v).
 \end{split}                                                       \tag{LCT20}
\]
次行只用补长超过 \(c_k\) 及正半定谱。首行控制的是可能带符号的谱和，单用正半定序不能给此逐点下端。

### 3.3　同时支配的带权形式

将 \(G_{\alpha,k}\) 放宽为只要求 \(I_j\) 的两端落在 \(D_{\alpha,k}\)，投到 \(I_j\) 后只增质量。LCT5、20 给
\[
 \boxed{\quad
 \sum_{\alpha\in\mathcal A}
        e^{-\lambda_\alpha(L-b_{j,k})}\Lambda_{\alpha,k}^{I_j}
    \ \le\ \frac2\tau \frac{Z_{L,k}}{Z_{T,k}}P_{L,k}^{I_j}.
 \quad}                                                           \tag{LCT21}
\]
各组端点事件互斥，故右侧常数无需乘分量数。\(Z_{L,k}\le Z_{T,k}\)，因所有一步特征值在 \([0,1]\)。将左边权降为 \(e^{-aL}\)，再投到任一短段，得
\[
         \sum_{\alpha\in\mathcal A}\Lambda_{\alpha,k}^{I}
                   \le (2/\tau)e^{aL}P_{L,k}^{I}
                             \qquad(|I|\le d).
                                                                    \tag{LCT22}
\]
取 \(a=0\) 即 LCT2。右边的整段测度还可包括分别生成的标签、数值读数、阈值判决及按本段已读资料作出的自适应选择。若先看段外资料再选出一段，只报告选中段，须另查选择分支是否本段可测。这里短段可以跨过短圆原点，放进长圆时须按提升段连续放置。

## 4　每个固定有限长度都可比较全圆的局部边缘

另有一个无需长补弧的结论。固定 \(R,R'\) 和 \(0<b<\min(R,R')\)，在同一提取上，两只**未筛圆**的宽 \(b\) 边缘互相满足小概率比较。具体为
\[
 \lim_{C\to\infty}\limsup_*
 P_{R,k}^{[b]}
 \left\{\frac{dP_{R,k}^{[b]}}{dP_{R',k}^{[b]}}>C\right\}=0 .
                                                                    \tag{LCT23}
\]
交换 \(R,R'\) 也成立。常数可依这两个长度，因而不能直接用于 \(R'\to\infty\)。

**证明。** 在 LCT7 的一个分量内只取物理列的闭空间。把 \(e^{s\lambda_\alpha}B_s\) 限在这里，记作 \(K_s^\alpha\)。用 [POS6、10–11](../physical-positive239/README.md) 和 [CLR §3.2、24f–g](../physical-column241/README.md) 的表示，\(\xi_\alpha\) 是概率底 \(\mu_\alpha\) 上的常数一。这也适用于最低能量为正的分量。确实，物理空间对绝对值封闭，因为对物理 \(f\) 有
\(\langle |f|,B_s|f|\rangle\ge\langle f,B_s f\rangle\to\|f\|^2\)
于 \(s\downarrow0\)，而 \(B_s\) 强趋物理投影。与理想相交仍是闭向量格。将可数稠密列截在 \(\pm n\xi_\alpha\) 之间，按 \(\xi_{\alpha,k}^2du\) 推其有界比值，取可数紧盒上的极限分布。内积和格运算保持，像含常数与坐标，格逼近给出全部 \(L^2(\mu_\alpha)\)。截断稠密性用 LCT7。按分量最低能量归一的 \(K_s^\alpha\) 仍为保正自伴收缩，固定常数，正时无零空间，长时趋常数投影。

其积分核 \(k_s^\alpha\) 几乎处处严格正。确实对 \(g\ge0\)，\(K_s^\alpha g\) 的支撑包含 \(g\) 的支撑，否则在丢掉的正测子集上截出 \(g_0\)，有 \(0\le\langle g_0,K_s^\alpha g_0\rangle\le\langle g_0,K_s^\alpha g\rangle=0\)，与正谱无核冲突。故正时支撑随时长增加。对两个非零非负向量的配对若某正时为零，则在此前全为零，正时谱展开的解析性使它处处为零，与长时极限冲突。半长 Hilbert–Schmidt 核的几乎每行非负且积分为一，再施半长核即得严格正性。

取本段任意 \(0\le F_k\le1\)。保留插入的路径核 \(V_{F,k}\) 范数至多一，逐格有 \(|V_{F,k}f|\le B_{b,k}|f|\)。在物理列上取矩阵元极限后，限到分量 \(\alpha\)，乘 \(e^{\lambda_\alpha b}\) 得核 \(v_\alpha\)，满足
\(0\le v_\alpha\le k_b^\alpha\) 几乎处处。可先在两端有限可测分割的每个矩形上用正向量和核支配，再将矩形简单函数上的泛函按 \(k_b^\alpha\) 的二范数延拓。两圆的插入相同。按 LCT6 截补弧后，
\[
    Z_R\lim_*E_{R,k} F_k=
      \sum_\alpha e^{-\lambda_\alpha R}
       \iint v_\alpha(u,v) k_{R-b}^\alpha(v,u)
                   \,d\mu_\alpha(u)d\mu_\alpha(v).
                                                                    \tag{LCT24}
\]
每个分量项均非负，被积两核的乘积可积，总尾由相应的热迹尾控制。

在每格令 \(F_k\) 为 \((dP_{R,k}^{[b]}-C\,dP_{R',k}^{[b]})\) 的正集指示。对 LCT24 两式相减，逐分量以 \(k_b^\alpha\) 放大正部，得
\[
 \begin{split}
 \limsup_* \int(dP_{R,k}^{[b]}-C\,dP_{R',k}^{[b]})_+
 \ \le\ \sum_\alpha\iint k_b^\alpha(u,v)
  \left[
  \frac{e^{-\lambda_\alpha R}}{Z_R} k_{R-b}^\alpha(v,u)
 -C\frac{e^{-\lambda_\alpha R'}}{Z_{R'}} k_{R'-b}^\alpha(v,u)
  \right]_+\,d\mu_\alpha^2 .
 \end{split}                                                       \tag{LCT25}
\]
右侧以第一项支配，总积分一，因第二热核严格正而随 \(C\to\infty\) 趋零。密度比大于 \(2C\) 处第一份测度至多为正部的两倍，得 LCT23。此证不需要对极限路径空间作绝对连续性的假设。

**可与前一筛选共用。** 取整数 \(T\le L<L_0\) 和 LCT13 的有限各段，LCT23 给一个共同阈值，使在 \(P_{T,k}\) 下任一密度比超出此值的总质量小于预留的 \(\eta/2\)。这些比值只看端墙，由 LCT5。将这一并集从 LCT16 的所有事件同时扣去，原筛选先用 \(\eta/2\)。增大常数后 LCT2、22 可对所有固定整数 \(L\ge T\) 同时使用，仍按有限菜单传限。对额外预定的有限实长菜单同理。仅需 \(L\to\infty\) 时完全不必作本节的额外删减。

### 4.1　只读两堵墙即可达到最坏系数

LCT25 实际取等。还可在短圆先选一批标记。设 \(A\) 是任意有限组，\(J_{A,\tau,k}\) 为左端墙上这些 LCT9 事件的并。全圆版本取 \(A\) 为所有分量，直接置 \(J_{A,\tau,k}=1\)。记
\[
   W^\alpha_R=e^{-\lambda_\alpha R}/Z_R,\qquad
   \mathcal D_A(C)=
      \lim_{\tau\downarrow0}\lim_*
       \sup_{0\le F_k\le1}
        \{E_{T,k}(J_{A,\tau,k}F_k)-C E_{L,k}F_k\},\quad C\ge0 .
                                                                  \tag{LCT25a}
\]
读段宽 \(b=d\)，内层上确界逐格取。对每组 \(\alpha\) 下式的 \(k^\alpha\) 都在同一端墙对上计算。则
\[
 \boxed{\displaystyle
   \mathcal D_A(C)=
       \sum_{\alpha\in A}\iint k_d^\alpha
       [W_T^\alpha k_{T-d}^\alpha-CW_L^\alpha k_{L-d}^\alpha]_+
                       \,d\mu_\alpha^2 .}
                                                                  \tag{LCT25b}
\]
这正是使该段的短圆次律受 \(C P_L^{[d]}\) 支配所需削去的最小质量的极限。逐格将两测度取较小者即可。上端沿 LCT25，在第一项先把左端乘子按 LCT11 换为相应投影。误差对所有 \(F_k\) 一致，因补弧可先截有限根，插入范数至多一。第二项中组外只给非正贡献。

**达到下端。** 只取 \(A\) 中有限多个分量。每份在 §4 的紧盒表示中选 \(0\le f_\alpha\le1\) 为两墙坐标的连续柱函数。令 \(Y_{\alpha,k}\) 是构造表示时的那些截幅比值，首列为零处补零。就在原格两堵端墙读
\[
   F_k(u,v)=\sum_{\alpha\ {\rm 所取}}
        H_{\alpha,\tau,k}(u)
          f_\alpha(Y_{\alpha,k}(u),Y_{\alpha,k}(v)).
\]
各项因左端分配互斥。对任一单墙连续柱函数 \(f\)，乘子 \(f(Y_{\alpha,k})\) 作用于 \(\xi_{\alpha,k}\) 后的极限正是表示中的 \(f\)。这先对坐标和常数作格运算成立，再用一致逼近。作用于本分量的任一物理列也成立，先以另一连续柱函数乘首列逼近该列，再用有界乘子范数。故对两端连续乘积，LCT11 截左墙，另把本段和补弧两段正长度的核都截有限根，就得到 LCT24 中 \(v_\alpha=f_\alpha k_d^\alpha\) 的项。具体地，含左乘子的迹先按本分量的列取，右侧两个相邻热核中连接左乘子的列都在本分量，跨分量矩阵元为零。用有限乘积和的一致逼近恢复一般连续柱函数。最后在两份有限测度 \(k_d^\alpha k_{T-d}^\alpha d\mu_\alpha^2,\ k_d^\alpha k_{L-d}^\alpha d\mu_\alpha^2\) 之和下，把正集指示按一范数逼近为这样的函数。增加所取分量即可。全程只读两堵原墙。

给预算 \(0<q\le1\)，在 LCT25a 的同一限序取 \(E_{L,k}F_k\le q\) 时 \(E_{T,k}(J_{A,\tau,k}F_k)\) 的逐格上确界极限，记为 \(\mathcal M_A(q)\)。有
\[
          \mathcal M_A(q)=\min_{0\le C\le1/q}\{Cq+\mathcal D_A(C)\}.
                                                                  \tag{LCT25c}
\]
逐格按两密度之比由高到低装满长圆质量 \(q\)，门槛上用私币取一部分。所用门槛就是右侧的一个极小点。大于 \(1/q\) 已不能改进 \(C=0\)。因各个差额上确界对 \(C\) 都是 1-Lipschitz，可先取紧区间有限网再读极限。给定组条件概率的最优上端还要除以 \(\sum_{\alpha\in A}p_\alpha(T)\)。LCT25b–c 是一段上的最优值，要求不同位置同时使用同一份筛选则仍按 §3。

## 5　换长的系数和随短圆周长变化的误差

以下可直接对实际原段作检验。固定 \(b=d\)，较短的读数补到这个宽度，也可给 \(d\) 留任意小的正余量。记
\[
 \begin{split}
  m_R(F)&=\lim_* E_{R,k}F_k,\qquad
  m_R^\alpha(F)=\lim_{\tau\downarrow0}\lim_*
                E_{R,k}[H_{\alpha,\tau,k}F_k],\\
  q_\alpha(F)&=\iint v_\alpha(u,v)\,d\mu_\alpha^2,\qquad
  \sigma_\alpha(s)=\operatorname{Tr}K_s^\alpha-1 .
 \end{split}                                                       \tag{LCT26}
\]
把标记放在本段的一道端墙，固定正距的其他位置等价，由 LCT12。若相对位置随原格改变，可在反例子列上先取位置聚点，再选第三堵墙与两个极限位置都隔开，分两次用 LCT12。首批标记可用 EA4，标记位置相同时用 LCT11、EA5 对两乘子之差平方乘 \(B_R\) 取迹。对每个共同聚点读式子即可。所有上界对同一菜单内的近优读数一致。

在 LCT24 中插这个端墙乘子，先截补弧有限根，再用 LCT11，即得第 \(\alpha\) 项恰为 \(Z_R m_R^\alpha(F)\)。另有
\[
 q_\alpha(F)
 =\lim_* \frac{\langle\xi_{\alpha,k},V_{F,k}\xi_{\alpha,k}\rangle}
                  {\langle\xi_{\alpha,k},B_{d,k}\xi_{\alpha,k}\rangle},
 \qquad
 |Z_R m_R^\alpha(F)-e^{-\lambda_\alpha R}q_\alpha(F)|
 \le e^{-\lambda_\alpha R}\sigma_\alpha(R-d).
                                                                    \tag{LCT27}
\]
分母趋 \(e^{-d\lambda_\alpha}\)。按分量最低能量归一的插入受 \(K_d^\alpha\) 正锥支配，算子范数至多一。截去补段的其余谱即得。零能分量的左式就是 BU8。

### 5.1　两只原圆之间的热迹差

先取**无标记**原律。对 \(|F_k|\le1\)，直接从 LCT5 用同一段的插入，两个补核之差在二次型序下非负。逐格有
\[
 \begin{split}
 |Z_{T,k} E_{T,k}F_k-Z_{L,k} E_{L,k}F_k|
    &\le Z_{T-d,k}-Z_{L-d,k},\\
 \operatorname{TV}(P_{T,k}^{[d]},P_{L,k}^{[d]})
    &\le\frac{Z_{T-d,k}-Z_{L-d,k}+Z_{T,k}-Z_{L,k}}{2 Z_{T,k}} .
 \end{split}                                                       \tag{LCT28}
\]
TV 取半一范。首式对谱展开每项用插入范数一，未把核差当作逐点非负。在 \(*\) 后取 \(T-d\ge c>0\)，令 \(\kappa>0\) 为首簇到余根的共同下界。末行至多
\[
                  (Z_c-r)e^{-\kappa(T-d-c)}/Z_T .
                                                                    \tag{LCT29}
\]
故当 \(T-d\to\infty\) 时，长圆上的小概率能直接转给整个未标记圆，适用任何 \(L\ge T\)。这里 \(T,L,d\) 都先固定后读 \(*\)，再任取变化列。若 \(T\) 固定或补长保持有界，仅靠 LCT29 不给消失。

对每个分量，先把本分量的底能量提出来，再对两个补段做同样的差。首列已精确抵消，所以
\[
 \left|Z_T m_T^\alpha(F)-e^{\lambda_\alpha(L-T)} Z_L m_L^\alpha(F)\right|
    \le e^{-\lambda_\alpha T}
         [\,\sigma_\alpha(T-d)-\sigma_\alpha(L-d)\,].
                                                                    \tag{LCT30}
\]
例如把任意若干首标记合为 \(A\)，包括 SEC5 的任一类。记 \(n_A=|A|>0\)，\(P_R^A\) 为给定该组的极限条件律，\(S_A(s)=\sum_{\nu\in A}\sigma_\nu(s)\)。对 \(0\le F\le1\) 有
\[
 \begin{split}
 E_{P_T^A}F
 &\le
 \frac{(n_A+S_A(L))E_{P_L^A}F+S_A(T-d)-S_A(L-d)}
      {n_A+S_A(T)}\\
 &\le
 \frac{Z_L m_L(F)+S_A(T-d)-S_A(L-d)}{n_A+S_A(T)} .
 \end{split}                                                       \tag{LCT31}
\]
同类只管单片数值表，这里不假定整段 \(q_\nu\) 在类内相同。使用长圆未标记律时，前项系数至多 \(Z_L/n_A\)，无需给每个成员各付一遍。

### 5.2　补长只有固定下界时，一个共同的消失模数

给 \(c>0\)，允许任意 \(T-d\ge c,\ L\ge T\)。在 \(K_s^\alpha\) 的实谱基 \(\psi_j\) 中写对应能量为 \(\lambda_\alpha+\Delta_j\)，包括 \(\psi_1=1,\Delta_1=0\)。定义**一堵墙**上的非负量和可积尾
\[
 D_{\alpha,c}(u)=\sum_j e^{-c\Delta_j}\psi_j(u)^2,\qquad
 H_{\alpha,c}(M)=\int (D_{\alpha,c}-M)_+\,d\mu_\alpha,\quad M\ge1 .
                                                                    \tag{LCT32}
\]
其均值 \(1+\sigma_\alpha(c)\) 有限，尾随 \(M\to\infty\) 消失。此定义用谱和，避免在零测对角上选核的版本。对 \(s\ge c\)，几乎处处有
\[
   k_s^\alpha(u,v)
      \le\sqrt{D_{\alpha,c}(u)D_{\alpha,c}(v)}
      \le (D_{\alpha,c}(u)+D_{\alpha,c}(v))/2 .
\]
在 LCT24 中将补核截到 \(M\)，余项用 \(v_\alpha\le k_d^\alpha\)。核 \(k_d^\alpha\) 关于两边均为概率核，按凸性得
\[
       Z_T m_T^\alpha(F)
       \ \le\ e^{-\lambda_\alpha T}
                   [ M q_\alpha(F)+H_{\alpha,c}(M)] .
                                                                    \tag{LCT33}
\]
因此取任一有限组 \(A\) 的最高底能量不超过 \(a\)，用 LCT27 **先乘分量权再相加**，得
\[
 \begin{split}
 x&=e^{a(L-T)} Z_L m_L(F)
         +\sum_{\alpha\in A}e^{-\lambda_\alpha T}\sigma_\alpha(L-d),\\
 \boxed{\quad
 Z_T\sum_{\alpha\in A}m_T^\alpha(F)
     \le \inf_{M\ge1}\left[
        M x+\sum_{\alpha\in A} e^{-\lambda_\alpha T}H_{\alpha,c}(M)
                    \right].\quad}
 \end{split}                                                       \tag{LCT34}
\]
可以将 \(x\) 的第一项换成精确的
\(Z_L\sum_{\alpha\in A} e^{\lambda_\alpha(L-T)}m_L^\alpha(F)\)。
按组条件化时用该组热和 \(\sum_{\alpha\in A}e^{-\lambda_\alpha T}(1+\sigma_\alpha(T))\) 除右边。在 \(0<x\le1\) 取 \(M=x^{-1/2}\)，得到
\[
  Z_T\sum_{\alpha\in A}m_T^\alpha(F)
        \le\sqrt{x}+\sum_{\alpha\in A} H_{\alpha,c}(x^{-1/2}).
                                                                    \tag{LCT35}
\]
\(x=0\) 时取极限。由
\(\sigma_\alpha(s)\le \sigma_\alpha(c)e^{-g_\alpha'(s-c)}\)
于 \(s\ge c\)，其中 \(g_\alpha'>0\) 为本分量内到下一根的任一下界，空尾取零。故对首标记的任意组，只要 \(L-d\to\infty\) 且 \(m_L(F)\to0\)，LCT35 在**所有** \(T-d\ge c\) 上都给条件概率趋零，包括 \(T\) 变化的情形。若 \(T\to\infty\) 还可加上 \(1-p(T)\le Ce^{-\kappa T}\)，从而控制整个原圆，即使 \(T-d\) 只有固定正下界。下面再去掉 \(L-d\to\infty\)。

**如何读墙尾。** 截到 \(n\) 项，LCT32 的尾误差至多 \(\sum_{j>n}e^{-c\Delta_j}\)。在原墙上用对应单位列的代表 \(f_{j,k}\) 和 \(\xi_{\alpha,k}\)，则截断尾等于
\[
 \lim_* \int
       \left(\sum_{j\le n}e^{-c\Delta_j} f_{j,k}(u)^2
                      -M\xi_{\alpha,k}(u)^2\right)_+\,du .
                                                                    \tag{LCT36}
\]
将列先截在 \(\pm B\xi_\alpha\) 之间即可用 §4 的比值表示。放开截幅时，平方误差的一范数由二范数差乘两范数之和控制。若另有 \(\int D_{\alpha,c}^{1+s}\,d\mu_\alpha\le C_s\)，则 \(H_{\alpha,c}(M)\le C_s M^{-s}\)，取 \(M=x^{-1/(1+s)}\) 给 \(O(x^{s/(1+s)})\)。这个矩条件是额外输入。LCT35 只用一阶可积尾。

### 5.3　同时变化的两只原圆，补长都只留 \(c\)

现在 \(0<c\le1,\ T-d\ge c,\ L\ge T\)。与 CLR24g 在一组固定长度取两尾不同，这里需同时处理 \(d\downarrow0\) 和无上界的补长。仍在单分量内，暂省 \(\alpha\)。令 \(0<\delta<1\)，
\[
 \begin{split}
 B_c(\delta)&=\mu^2\{k_c<2\delta\},\\
 H^-_c(\delta)&=\min\left(1,\ \inf_{b>0}\max\left\{
       \frac{\sigma(c)-\sigma(c+b)}{1-\delta},\quad
       \sqrt{2(1+\sigma(2b)) B_c(\delta)}
                                 \right\}\right).
 \end{split}                                                       \tag{LCT37}
\]
此处 \(B_c(\delta)\) 表一个数，\(k_c\) 是按分量最低能量归一的核。对一切 \(s\ge c,d>0\)，
\[
 \iint_{\{k_s<\delta\}} k_d\,d\mu^2\le H^-_c(\delta),
       \qquad H^-_c(\delta)\longrightarrow0\quad(\delta\downarrow0).
                                                                    \tag{LCT38}
\]

* 若 \(d\le b\)，在两墙上写
\[
 k_s(u,v)=\tfrac12(D_s(u)+D_s(v))
       -\tfrac12\sum_j e^{-s\Delta_j}(\psi_j(u)-\psi_j(v))^2 .
\]
常数一列给 \(D_s\ge1\)。最后的半平方和在 \(k_d\,d\mu^2\) 下均值为
\(\sum_j e^{-s\Delta_j}(1-e^{-d\Delta_j})\le \sigma(c)-\sigma(c+b)\)。
用一次 Markov 不等式即可。
* 若 \(d\ge b\)，对 \(s>c\) 用 \(K_{s-c}\) 在一端做概率平均，
\[
  \delta\,\mu^2\{k_s<\delta\}
       \le\iint(2\delta-k_s)_+
       \le\iint(2\delta-k_c)_+\le2\delta B_c(\delta).
\]
\(s=c\) 也成立。在所取集合上对 \(k_d\) 用 Cauchy，
\(\|k_d\|_2^2=1+\sigma(2d)\le1+\sigma(2b)\)。

取两者上端，再对 \(b\) 取下确界。先固定小 \(b\)，因 \(k_c>0\) 几乎处处，第二项趋零。第一项再让 \(b\downarrow0\)，由固定正热长的迹连续性消失。这一步同时解决读段短到无法一致使用 Hilbert–Schmidt 范数的情形。

**两墙低尾的有限截断。** 取 \(k_{c,n}=\sum_{j\le n}e^{-c\Delta_j}\psi_j\otimes\psi_j\)。由平方尾，
\[
 B_c(\delta)\le
   \mu^2\{k_{c,n}<3\delta\}
           +\delta^{-2}\sum_{j>n}e^{-2c\Delta_j}.
                                                                    \tag{LCT38a}
\]
第一项可用两堵独立原墙的 \(\xi_{\alpha,k}^2du\) 底及 LCT36 的列比值来上取。用连续函数在 \(3\delta\) 以下取一、到 \(4\delta\) 降至零，免去门槛原子问题。固定 \(\delta\) 时先增 \(n\)，再送 \(\delta\downarrow0\)，这个上端仍消失。这里独立墙只用来核对模数，原概率始终保留真实补弧。

恢复下标，写 \(A_\alpha(R)=e^{\lambda_\alpha R}Z_R m_R^\alpha(F)\)。由 \(v_\alpha\le k_d^\alpha\) 和 LCT38，
\[
 q_\alpha(F)\le\delta^{-1} A_\alpha(L)+H^-_{\alpha,c}(\delta),\qquad
 A_\alpha(T)\le\frac{M}{\delta} A_\alpha(L)
                       + M H^-_{\alpha,c}(\delta)+H_{\alpha,c}(M).
                                                                    \tag{LCT39}
\]
在任何一组首标记相加再除该组热和，可见 \(m_L(F)\to0\) 已足以使短圆各组条件概率趋零。若 \(T\to\infty\)，由 SEC4 一并得到未标记原律 \(m_T(F)\to0\)，无需 \(L-d\to\infty\)，也不约束 \(L/T\)。

**还可直接控制全部正能量分量。** 置
\[
 \theta=\frac{T-1}{L-1},\qquad
 D^-_c(\delta)=\sum_\alpha e^{-\lambda_\alpha}H^-_{\alpha,c}(\delta),\qquad
 D^+_c(M)=\sum_\alpha e^{-\lambda_\alpha}H_{\alpha,c}(M).
\]
两和分别由 \(Z_1,Z_c\) 支配，随 \(\delta\downarrow0,M\uparrow\infty\) 趋零。第二项用 \(c\le1\) 和 LCT32。因 \(A_\alpha(L)\le1+\sigma_\alpha(L)\)，有
\(\sum_\alpha e^{-\lambda_\alpha}A_\alpha(L)\le Z_1\)。又
\(\sum_\alpha e^{-L\lambda_\alpha}A_\alpha(L)=Z_L m_L(F)\)。
在这两份**同一 \(A_\alpha(L)\)** 的表上作 Hölder，\(T=(1-\theta)+\theta L\)。乘 LCT39 以 \(e^{-\lambda_\alpha T}\) 再相加得到
\[
 \boxed{\quad
 Z_T m_T(F)\le
   \inf_{M\ge1,\ 0<\delta<1}\left\{
    \frac{M}{\delta}\,Z_1^{1-\theta}(Z_L m_L(F))^\theta
                  + M D^-_c(\delta)+D^+_c(M)\right\}.
 \quad}                                                           \tag{LCT40}
\]
先定大 \(M\)，再定小 \(\delta\)。特别在 \(L/T\) 有上界时，长圆小概率**一致**转入全短圆。一般只要 \(m_L(F)^\theta\to0\) 也足够。固定 \(T\)、\(L\to\infty\) 时，\(\theta\to0\)，LCT40 保留了这种损失。§5 的一致性针对每个合规段上全体读数的概率上端。要求在所有位置共享一次实际筛选时用 LCT16–22，筛选精度可依 \(T,d\)。

## 6　原未标记律的精确边界

### 6.1　能留下多少质量

固定 \(T,d\) 及 \(a\ge0\)。在 LCT1 的同一提取上允许读数依赖 \(L\)。用 \(\bar m_R(F_L)\) 表其 \(*\) 上限，也允许再对 \(h\downarrow0\) 取上限。则
\[
 \boxed{\displaystyle
 \sup_{\{F_L:\ e^{aL}\bar m_L(F_L)\ \longrightarrow\ 0\}}
           \ \limsup_{L\to\infty}\bar m_T(F_L)
       =p_{>a}(T).
 }
                                                                    \tag{LCT41}
\]
左边限于 \(0\le F_L\le1\) 的本段读数，只用事件指示也相同。上端从 LCT17、22 立刻得到，因 \(\eta>0\) 任意。也可直接用 LCT34。下端只读一堵墙，取事件
\[
        F_{\tau,k}=1_{\{\text{所有 }\lambda_\alpha\le a
                          \text{ 的 }H_{\alpha,\tau,k}\text{ 均为零}\}} .
                                                                    \tag{LCT42}
\]
在每个固定 \(R\) 上依次读 \(*\)、送 \(\tau\downarrow0\)，LCT11–12 给 \(p_{>a}(R)\)。若尚有较高底能量，其最小值 \(\lambda_*>a\)，故
\[
       p_{>a}(L)\le Z_1 e^{-\lambda_*(L-1)}/Z_L .
                                                                    \tag{LCT43}
\]
没有高分量时尾为零。可直接令 \(\tau=h\)，也可逐 \(L\) 先选固定的 \(\tau_L\)，使两圆的极限误差都小于 \(e^{-(a+1)L}\)，两圆读同一事件。这给下端，未要求同时在一个原格处理无界长度。

**临界系数。** 若长圆概率只压到 \(s e^{-aL}\)，其中 \(s>0\) 固定且 \(a=0\) 时取 \(s\le1\)，恰好在 \(\lambda_\alpha=a\) 的分量还需计权。固定 \(T,d\) 并在 \(\mathcal D_A,\mathcal M_A\) 中标出变量 \(L\)。对 \(C>0\)，LCT25b 给
\[
 \begin{split}
 \lim_{L\to\infty}\mathcal D_{A,L}(C e^{aL})&=
  \sum_{\alpha\in A:\,\lambda_\alpha>a}p_\alpha(T)+R_{A,a}(C),\\
 R_{A,a}(C)&=
  \sum_{\alpha\in A:\,\lambda_\alpha=a}
   \iint k_d^\alpha
       [ W_T^\alpha k_{T-d}^\alpha-C/r]_+\,d\mu_\alpha^2 .
 \end{split}                                                       \tag{LCT43a}
\]
确实 \(Z_L\to r,\ k_{L-d}^\alpha\to1\) 于二范数，括号第二项的系数是 \(C e^{(a-\lambda_\alpha)L}/Z_L\)。低于 \(a\) 时第二项依测度趋无穷，高于 \(a\) 时依测度趋零，正部乘 \(k_d^\alpha\) 由可积的短圆项支配。各分量再按 \(p_\alpha(T)\) 求和。故
\[
 \boxed{\displaystyle
 \lim_{L\to\infty}\mathcal M_{A,L}(s e^{-aL})
    =\sum_{\alpha\in A:\,\lambda_\alpha>a}p_\alpha(T)
       +\min_{0\le C\le1/s}\{Cs+R_{A,a}(C)\}.}
                                                                   \tag{LCT43b}
\]
极小式的 \(C=0\) 按右连续延拓。证明中先在 LCT25c 作尺度替换。上端取任意固定 \(C>0\) 后再取下确界。下端沿极小点趋 \(C_*\) 的子列，差额项由单调性下界于任意固定 \(C'>C_*\) 的差额，套 LCT43a 再降 \(C'\) 至 \(C_*\)。无需在 \(C=0\) 交换两限。特别 \(a=0\) 时每个首标记都用同一系数 \(C/r\)，其短圆热权仍分别取实际 \(k_{T-d}^\alpha/Z_T\)。

所以 \(a=0\) 时，固定 \(T\) 的普遍全圆传递等价于
\[
    1-p(T)=0
    \quad\Longleftrightarrow\quad
   \text{每个有正物理热权的谱方向均在首批理想之和内}.
                                                                    \tag{LCT44}
\]
由于每份的正时热权严格正，该判据与选哪个固定 \(T\) 无关。它可用 LCT42 的单墙极限直接反查。若只知 SEC4，则仍有质量 \(p(T)\ge r/Z_T\ge1-Ce^{-\kappa T}\) 的全部首标记结论。若对每个固定 \(a\) 都有 LCT41 的衰减，则 \(p_{>a}(T)\downarrow0\) 给全圆。这里讨论最坏的本段读数，某一特定事件是否还能在余下部分消失可另验。

### 6.2　两态反查和不能交换的极限

在两点计数底取 \(v=(k,1)/\sqrt{k^2+1}\)、\(u=(1,-k)/\sqrt{k^2+1}\)，一步矩阵 \(vv^\top+b_k^{1/k}uu^\top\)，\(0<b_k<1\)。每格严格正、实对称正定，物理整周 \(R\) 的第二点概率为
\[
 P_{R,k}\{X=2\}=\frac{1+k^2 b_k^R}{(1+k^2)(1+b_k^R)} .
                                                                    \tag{LCT45}
\]
取 \(b_k=1/2\)，首列理想在物理极限只见第一点，第二点在 \(T\) 圆留 \(1/(2^T+1)\)，在长圆消失。取 \(b_k=k/(k+1)\)，固定 \(R\) 后两根都进首簇，第二点概率趋 \(1/2\)。若改为 \(L=k^2\) 同时增长，第二点概率趋零，即使只要求首标记结论也会出错。另一个边界是读满 \(d=T\)。在提升段上比较两端的同址切向键是否相等，短圆因识别而必相等，长圆两道不同墙在原格有连续密度，事件概率为零。

### 6.3　只给全部谱和隙仍不能指定消失速度

对每个 \(k\) 取 \(k\) 个独立二态坐标，第 \(j\) 个的平稳概率为 \((1-\pi_j,\pi_j)\)，\(0<\pi_j\le1/2\)。令 \(P_j\) 为常数投影，取
\[
   B_{s,k}=\bigotimes_{j=1}^k
         [P_j+e^{-js}(I-P_j)],\qquad
   Z_{s,k}=\prod_{j=1}^k(1+e^{-js})\le\exp(1/(e^s-1)).
                                                                    \tag{LCT46}
\]
在积概率底的 \(L^2\) 上自伴，真一步用 \(s=1/k\)，所有元素严格正。谱和单位隙与 \(\pi_j\) 全无关系。每个固定有限能量列只用有限多个坐标，受一个有限倍常数一支配，故只有一个首理想且 \(p(T)=1\)。第 \(j\) 位取一的墙事件 \(E_j\) 满足
\[
   m_R(E_j)=\frac{\pi_j+(1-\pi_j)e^{-jR}}{1+e^{-jR}},
   \qquad m_T(E_j)\ge \tfrac12 e^{-jT},\qquad
                \lim_{L\to\infty}m_L(E_j)=\pi_j .
                                                                    \tag{LCT47}
\]
给任何事先指定的单调模数 \(\omega(t)\downarrow0\) 于 \(t\downarrow0\)，取 \(\pi_j\) 使 \(\omega(2\pi_j)\le e^{-2jT}\)。再取递增整数 \(L_j\) 使 \(m_{L_j}(E_j)\le2\pi_j\)。于是即使允许乘一个依模型的固定常数，\(\omega(m_{L_j}(E_j))\) 也不能上控 \(m_T(E_j)\)。若另加一项仅随 \(L\) 趋零的误差，可把 \(L_j\) 再放大来压低它。这解释了 LCT35、40 中真正的墙尾输入。两态及乘积例仅检验从正传递与谱资料推出更强断言的步骤，未构造四维 Wilson 史，不能据此断言原作用存在隐藏分量。


## 7　复算入口与边界

在项目根运行

```sh
cd math_tools/handoffs/2026-12-15/physical-contiguity242
python3 -IB check.py --lean
```

仅需已有 NumPy、Lean 4.32.0 与 VerifiedCore 的 Mathlib 缓存。脚本直接读取本目录的 Lean 源码，不调用构建器，不写文件。去掉 `--lean` 可只跑有限表。

* **精确有理数。** 四个分量中两份有相同首值。先枚举 21,504 条完整周期路径，筛同一组墙后再逐位置投影，检查 158 个短段覆盖、24,360 个投影原子、73,080 个私币结果和 24 份单墙余量。另算 298 项两态比较与 7 项同步增长的反向对照。LCT25、43 的两端与内部检验比较 405 次，按分数装入长圆预算 540 次，其中 450 次在门槛原子上取真分数。180 次临界系数检验中 \(L=128\) 与 LCT43b 极限的差都小于 \(10^{-18}\)。
* **有限浮点核。** 48 张逐格严格正且首簇分裂的转移表，检查 5,568 个带符号补弧估计，其中 998 处 LCT19 右侧不超过 \(1/2\)，四个分量分别有 288、288、206、216 处。另核 5,760 个分量读数、4,320 个分组比较和 23,040 个 LCT40 模数上端，包含真内部墙、极短读段和仅留固定补长的读段。最大浮点等式残差小于 \(2\cdot10^{-11}\)。这组是有限数值核查，不作严格区间证明。
* **Lean。** 警告作错，逐名核对 42 个引理的声明及公理，限标准三项。包括低列近似、门槛处随机化、有限和、标量误差和可数和 Hölder 插值。原作用、极限空间、可测核和测度过限仍在正文中论证。未进行四维生产采样，未建立或排除所用物理合取。
