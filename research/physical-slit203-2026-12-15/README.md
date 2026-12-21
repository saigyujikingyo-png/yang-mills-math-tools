# 第 203 轮　只留一张原片后的条件慢方向

主控 SL，2026-12-21。配套[分工与原假设](math_tools/handoffs/2026-12-15/physical-slit203/INPUT.md)、[NG](math_tools/handoffs/2026-12-15/physical-native203/README.md)、[ET](math_tools/handoffs/2026-12-15/physical-thermal203/README.md)、[DR](math_tools/handoffs/2026-12-15/physical-repeat203/README.md)。本篇用原四维各向同性基本表示 \(SU(2)\) Wilson 圆，在静态边缘上做估计。真时间、全场辅助扩散时间和缺口内的人为演化时间分别记账。

## 1　要检验的剩余分支

沿 [WN1–2](math_tools/handoffs/2026-12-15/physical-window202/README.md) 的普通 S1、标准 \(X_m\) 有界、压力 \(b_m=u_m^4 P(\infty,u_m,u_m,u_m)\) 有正上极限的共同峰列。取同一原历史、原指定支撑相和共同体积减法。相容原格上，长度以 \(u_m=2^m u_0\) 计，\((t,x,y,z)=(4,T,8,32)\)，时间长 \(N\) 格。所有几何选择每批先定有限物理菜单，再取充分晚原外盒、其中充分细原格，读原二重限，然后增 \(m\)，最后增固定整数 \(T\)。会用到 \(T\) 依赖的任意小正时距，均在原细化前给定。\(o_*(1)\) 表在每个固定菜单的内限和层限消失。只用原正转移的整数格幂。

具体地，标准布局在空间 \(4,8,32\)、单位热长，S1 给标准热概率 \(p_{mi}\) 的
\(X_m\sum_i p_{mi}(X_mp_{mi}-1)^2=O(1)\)，\(X_m=1/\sum_i p_{mi}^2\)。工作长管的真空归零全 Gauss 转移为 \(S\)，根为 \(z_i\)，正首根一。取
\[
 K_j=\operatorname{Tr} S^j,\quad K=K_N,\quad R=K_{N/2}/K,\quad
 p_i=z_i^N/K,\quad X(T)=1/\sum_i p_i^2,\qquad
 \gamma T\le\log K\le CT,\quad\log R\le CT .\tag{SL1}
\]
这些量在有限原格上取值，界按 [BU1–8](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 留内限小余量。沿长轴换时后前 \(r\) 根趋首根，后根有共同正间隔。这个 \(r\) 与各物理相是否相同未作识别。

研究 WN2 未在进一步子列上成立的情形，即对一个固定 \(c>0\)，原全场扩散 \(\exp(-cN^2\beta^{-1}d^*d)\) 前后同一时刻两份原片不以一致正概率给出正比例 \(T\) 的信息密度。这里只需 [BU28–32](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的单片消失，即换轴各开段分量中，固定空间窗的初片与隔正时间隙的该窗原读数矩形协方差上确界趋零。后者也可直接作为假设，见 WN6–10。本篇没有预设任何增长格层数的带消失。

初片 \(U=X_0\sim\pi\) 是完整原空间边表。沿 \(x\) 删宽 \(g\) 的一段，记余片 \(A\)、删去的空间边 \(G\)、\(d=3|G|\)，\(D T^{-1/3}\le g\le T/2\)，\(D\) 充分大。跨口边归入 \(G\)。每个 \(A=a\) 上，\(\nu_a\) 是 \(G\) 的真条件边缘，原圆其余场全部积分，含时间边。\(E\) 不加注时按真实原圆。常用的单位热列及其一步界为
\[
 F_i(U)=z_i^{N/2}\phi_i(U)/\sqrt{S^N(U,U)},\quad
 |F|=1,\quad E F\otimes F=\operatorname{diag}(p_i),\quad
 E|F(X_1)-F(U)|^2\le 12\delta_1,\quad
 \delta_1=K_{N-1}/K-1\le e^{2\log R/N}-1 . \tag{SL2}
\]
见 [DAP32–36](math_tools/handoffs/2026-12-15/physical-aperture199/README.md)。特别 \(N\delta_1\le CT+o_*(1)\)。用 \(s_n(C)\) 表正迹类算子 \(C\) 的前 \(n\) 大根和，单片消失给
\[
 E s_n(E[F\otimes F\mid A])\le
 \sum_{i\le rn}p_i^\downarrow+\epsilon_T
 \le\sqrt{rn/X(T)}+\epsilon_T,\qquad
 \epsilon_T=Ce^{-c_0T}+o_*(1).\tag{SL3}
\]
这是 [QA58–61](math_tools/handoffs/2026-12-15/physical-quiet202/README.md)。QA2 用连通余段与远处整张真片，后者可取预定 \(0<d_0(T)\le e^{-2T}/T\)。用 DAP36 把热列换回初片，投影误差不乘所选秩。式 SL3 可对全部 \(n\) 用相同误差。

## 2　单片重抽的直接检验

给 \(A=a\)，在真场中再读变量 \(Y\)，使 \(X_1\) 可从 \((a,Y)\) 恢复。可读 \(Y=X_1\)，可读除 \(G\) 以外全部原变量。对 \(h\in L^2(\nu_a)\) 令
\[
       R_a h=E[E[h(G)\mid A,Y]\mid A=a,G],\qquad 0\le R_a\le I .
       \tag{SL4}
\]
每次从当前 \(G\) 依真条件律新抽 \(Y\)，再重抽 \(G\)，无须把 \(Y\) 留至下一步。正算子序来自条件期望及其伴随。两次条件抽样中的补弧权重均保留。给完整外部时，第二步为固定外部墙下的联合条件热浴，不能以各边独立替换。对任意这样的读法
\[
   E\sum_i\langle F_i,(I-R_A)F_i\rangle_{\nu_A}
     = E\operatorname{Var}(F\mid A,Y)\le 12\delta_1 .\tag{SL5}
\]
方差取全坐标和，只用 \(F(X_1)\) 作预测。若按颜色逐组仅重抽 \(G\) 的子集，固定其余 \(G\)，每一组在完整外部条件下同样有此界。对任意预先给定的凸组合仍成立。

以 \(D_A(t)\) 记 \(N(I-R_A)\) 在 \([0,t]\) 的谱投影维数，含常数方向。若 \(D_A(t)\le n\)，将热列视为系数空间到 \(L^2(\nu_A)\) 的算子，低窗投影保留的 HS 平方不超过 SL3 的被积函数，其余至多为 \(N/t\) 倍的 SL5 条件费用。于是
\[
       \Pr\{D_A(t)\le n\}
       \le \sqrt{rn/X(T)}+\epsilon_T+12N\delta_1/t .\tag{SL6}
\]
这里及以下谱投影维数允许无穷。\(t=C_\eta T\) 时已能以失败概率 \(\le\eta+o_*(1)\) 收回 \(c_\eta X(T)\) 个非常数方向。用 \(Y=X_1\) 时在每个有限格核光滑且严格正，常数根唯一。读法增多导致冻结量变多时，不能凭 SL6 推出扣尽所有不变量后的维数。只读 \(X_1\) 的结论也不把传递矩阵当成这次条件更新。

这个检验没有给 \(g/T\) 的体积分配。即使给定外部使某组边独立，乘积律的整体方差也只给逐边条件方差**之和的下界**。全阶张量积的例子可使逐边之和大整组边数倍。

## 3　真作用得分在边缘化下的二阶控制

以下估计不要求消失，固定所有给定的 \(A=a\) 也成立。设 \(p\) 是剩余全部变量对积 Haar 的密度，只沿 \(G\) 求导。记
\[
 s=\nabla_G\log p,\qquad H=\nabla_G^2\log p,\qquad
 J=\Delta_G p/p=\operatorname{tr}H+|s|^2 ,
 \tag{SL7}
\]
\(\Delta\) 为非正 Laplacian。每根边六面，至多十八根异边与之共面，[WF10](math_tools/handoffs/2026-12-15/physical-forms162/README.md) 给 \(\|H\|_{\rm op}\le b=24\beta\)。下文取 \(\beta\ge1\)。以下加横线时先取 \(\nu_a\) 的密度，再作 SL7。对数密度求导得
\[
 \bar s=E[s\mid U],\quad\bar J=E[J\mid U],\quad
 \bar H=E[H\mid U]+\Gamma,\qquad
 \Gamma=\operatorname{Cov}(s\mid U)\succeq0 .\tag{SL8}
\]
\(\Gamma\) 只来自两侧电面力，正对应 [NG3–5](math_tools/handoffs/2026-12-15/physical-native203/README.md) 的 \(\beta C\) 的缺口主块。本节中的 \(E_a\) 对全部未给变量取真条件积分。

直接分部给
\[
 E_a|s|^2\le bd,\quad E_a|s|^4=-E_a[(\operatorname{tr}H)|s|^2+2H(s,s)]
      \le b^2 d(d+2) .\tag{SL9}
\]
对 \(L=\Delta_G+s\cdot\nabla_G\) 用加权 Bochner 于 \(\log p\)，因 \(L\log p=J\) 且乘积三球 Ricci 为 \(2I\)，
\[
 E_a J^2=E_a[\|H\|_{\rm HS}^2+2|s|^2-H(s,s)]
        \le 2b^2d+2bd\le 3b^2d,\qquad
 E_a J|s|^2=-2 E_a H(s,s).\tag{SL10}
\]
亦可先固定所有其它原边再分部。对边缘用同一恒等式和 SL8–10 的条件 Jensen，得到
\[
 \begin{split}
 E_a\|\bar H\|_{\rm HS}^2
 &= E_a[\bar J^2-2|\bar s|^2-\bar J|\bar s|^2/2]\\
 &\le 3 b^2 d+\tfrac12\sqrt{3b^2d\,b^2d(d+2)}
 \le \tfrac92 b^2d^{3/2},\\
 E_a\|\Gamma\|_{\rm HS}^2&\le 11 b^2 d^{3/2}.
 \end{split}\tag{SL11}
\]
最后一行可用平方三角。其用途是**同时**控制所有依 \(U\) 选择的方向。若 \(0\le P(U)\le I\) 秩至多 \(j\)，
\[
 E_a\operatorname{tr}(P\Gamma)\le\sqrt{11j}\,b d^{3/4}.\tag{SL12}
\]
给定余片时无须对 \(s\) 各分量作独立近似。即使 \(j=1\)，SL12 也远没有给 \(O(\beta)\) 的上端。

## 4　小秩修改的确切代价

### 4.1　一张片上同时读任意多份可预报量

取全片以外变量的一个实有限维光滑读数 \(Y\)，维数 \(j\)，允许使用 \(A\)，沿 \(G\) 显式导数为零。以 \(B(U)=E[Y\mid U],\ \Sigma(U)=\operatorname{Cov}(Y\mid U),\ D_B=d_G B\) 记其预测、条件方差及预测的微分。给定 \(U\)，\(D_B=\operatorname{Cov}(Y,s\mid U)\)。对任意固定 \(\varepsilon>0\) 置
\[
  Q=D_B^*(\Sigma+\varepsilon I)^{-1}D_B,\qquad
  M=(I+Q/(\beta h))^{-1},\qquad h>0 .
  \tag{SL13}
\]
\(Q\) 的秩至多 \(j\)，联合协方差的 Schur 补给 \(0\le Q\le\Gamma\)。由 \(D_B=(\Sigma+\varepsilon I)^{1/2} D'\) 及 \(D'^*D'=Q\)，有
\[
 D_B M D_B^*\preceq\beta h(\Sigma+\varepsilon I),\qquad
 \frac1d E_a\operatorname{tr}(M^{-1}-I)
   \le \frac{24\sqrt{11j}}{h d^{1/4}}.\tag{SL14}
\]
第一式对每个构形成立，因 \(x/(1+x/(\beta h))\le\beta h\)。第二式直接以 \(Q\) 的支撑投影套 SL12。并有逐点 \(\operatorname{rank}(I-M)\le j\)，
\[
 \frac1d E_a\|M^{-1}-I\|_{\rm HS}^2
       \le 11\cdot24^2\,\sqrt d/h^2 . \tag{SL15}
\]
平方均值这一项未必趋零。有限格取正的 \(\varepsilon\) 保证 \(M\) 光滑、椭圆。新扩散是
\[
             {\cal H}_{a,M}=(N/\beta)d_G^* M d_G,
 \tag{SL16}
\]
其不变律仍为 \(\nu_a\)，散度用该律，包括 \(M\) 的导数。单位系数扩散另见 NG。沿 \(Q\) 支撑有时必须减慢许多倍，绝不能由 SL14 的平均误差将 SL16 换回 \(M=I\)。

### 4.2　给所有缺口共用一个全片张量

实际上不必按缺口改速。先在上文以整片为 \(G\)，维数 \(d_{\rm all}\)，计算一个 \(Q_{\rm all}\)。对每个缺口以 \(I_G\) 表其切向量到全片的等距嵌入。须限制**逆矩阵**，
\[
 M_G=(I_G^*M_{\rm all}^{-1}I_G)^{-1},
 \qquad M_{\rm all}=(I+Q_{\rm all}/(\beta h))^{-1}.
 \tag{SL17}
\]
这正好给各口 SL13，故 SL14 对每一个给定余片都有效。直接取 \(I_G^*M_{\rm all}I_G\) 一般过大。同理，非负权的多个读数可先拼成一个向量；在固定秩预算内同一个张量给出所有线性组合及交叉项的 Loewner 上界，秩指总输出维数。这里只用条件协方差，没有把不同缺口的张量作独立近似。

### 4.3　只需保留真热谱的有限部分

取 \(I=\{i:-N\log z_i\le 2\log R+2T\}\)。舍掉零根。给定的完整重根空间全部保留，令 \(F_I\) 为对应坐标，\(j=|I|\)。由 \(E_p z_i^{-N/2}=R\) 及每个保留权的下界，
\[
       j\le K R^2 e^{2T},\qquad
       E|F-F_I|^2\le e^{-T} .\tag{SL18}
\]
有限 \(T\) 时 \(j\) 有与细格无关的上端。取 \(Y=F_I(X_1)\)，全片只制一份 SL13，\(\varepsilon=1/(Nj)\)。截断列补零还原至原空间。由 SL2
\[
 E|F-B|^2\le12\delta_1+e^{-T},\qquad
 E\operatorname{tr}\Sigma\le12\delta_1,\qquad E|B|^2\ge1-e^{-T}-12\delta_1 .
 \tag{SL19}
\]
按 SL17，每处缺口的真实张量均保点规对称及全片共同平移对称（移动缺口时同步移动变量）。只有热谱系数空间内发生正交基变化，不挑破重根。由 SL14
\[
 E\,\langle B,{\cal H}_{A,M_G}B\rangle
  \le h(12N\delta_1+1),\qquad
 \sup_a E_a\operatorname{tr}(M_G^{-1}-I)/d
  \le C e^{C'T}/(h d^{1/4}).\tag{SL20}
\]
这里的 \(B\) 在标量上的型按坐标相加。取 \(h=g/T\)，第二项在内限消失，因每个固定菜单 \(d\asymp gN^3\) 且 \(N\to\infty\)。张量满足
\[
 \Pr\{\dim{\bf1}_{[0,t]}({\cal H}_{A,M_G})\le n\}
 \le \sqrt{rn/X(T)}+C g/t+Ce^{-c_1T}+o_*(1) .\tag{SL21}
\]
理由是将 SL3 的投影换成 \(B\) 只损至多 \(2\sqrt{12\delta_1+e^{-T}}\)，用 SL19 控制质量差、SL20 控制窗外费用。谱可数点规不变方向；常数根唯一。故 WN17–18 的计数与热迹结论传到一张片上的 SL16，具体取 \(n=\lfloor \eta^2 X(T)/(16r)\rfloor,\ t=C_\eta g\)，失率至多 \(\eta+o_*(1)\)。在同一事件上用 QA63–64 的 \(\log(X(T)/K)\ge cT-C\)，取足够小的 \(c_\eta>0\)，
\[
  \operatorname{Tr}\exp[-(c_\eta T/g){\cal H}_{A,M_G}]
      \ge K e^{cT/2} . \tag{SL22}
\]
这一步有一项重要限制。**小平均逆度量改动单独不足以检验原速。** 甚至取 \(h=N^{-1/2}\)，在固定物理菜单内 SL20 两端仍趋零，任一固定的可预报有限列都可因而显得极慢。核心是给出该效应确实能集中到低秩方向上的条件机制。必须另行排除该机制，或在真实单位度量上直接估计。

## 5　原速失配时，单位方向必须读入多少场信息

本节回到 **单位系数**，给一个同时使用许多口的反向检验。不同口只在证明中相加。先在同一张初片预定 \(q\) 个互不相交的口，删边集的并记 \(G_*\)，余片 \(A_*\)。以下 \(j,Q,\Sigma,B,\varepsilon\) 均取 SL18–19 那一份有限表，\(Q_*=I_{G_*}^*Q_{\rm all}I_{G_*}\)。令
\[
   L_i=(N/\beta)d_i^*d_i,\quad T_i=(1+s_0 L_i)^{-1},\quad
   J_i=\sqrt{s_0N/\beta}\,d_i T_i B,\quad J_*=\sum_i J_i,
   \quad \eta=q^{-1}\sum_i\langle B,(1-T_i)B\rangle .\tag{SL23}
\]
\(s_0>0\) 是预定参数，\(L_i\) 按 \(\pi\) 取伴随，即给该口自己的余片后在条件边缘演化。每个 \(J_i\) 看作从联合切空间到 \(j\) 维的矩阵，其它槽补零。由 \(x/(1+x)^2\le1/4\)、口不相交及 SL19，
\[
 E\|J_*\|_{\rm HS}^2\le q/4,\qquad
 q\eta=\sqrt{s_0 N/\beta}\ E\langle d_{G_*}B,J_*\rangle_{\rm HS} .
 \tag{SL24}
\]
直接取 SL13 的 \(D'=(\Sigma+\varepsilon I)^{-1/2}d_{G_*}B\)，故 \(Q_*=D'^*D'\)。用 \(D'J_*^*\) 与 \((\Sigma+\varepsilon I)^{1/2}\) 的矩阵 Cauchy，得到
\[
 \boxed{\quad
 E\operatorname{tr}(J_* Q_* J_*^*)/\beta
       \ \ge\ \frac{q^2\eta^2}{s_0(12N\delta_1+1)}.
 \quad} \tag{SL25}
\]
保持两口间所有交叉。这里允许用只由**下一片有限热列**解释的矩阵 \(Q_*\) 代替 NG18 中全部双侧得分协方差。其秩与固定菜单的细化无关。\(Q_*\) 仍在原真圆求，不能只用正时间电力。若能证明左侧为 \(o(q^2/(s_0T))\)，则平均原速失配趋零，说明如下。

令 \(D_i^{\rm aux}=E\|F(U_{s_0}^{(i)})-F(U)\|^2\)，这里读原片热列，两个场的耦合来自 \(e^{-s_0 L_i}\) 的**辅助扩散**。由 \(1-e^{-x}\le2x/(1+x)\)，在两端插入 \(B\) 用二范三角，
\[
       \sqrt{q^{-1}\textstyle\sum_i D_i^{\rm aux}}
          \le 2\sqrt{\eta}+2\sqrt{12\delta_1+e^{-T}} .\tag{SL26}
\]
预定等宽同移口时每口的原期望相同。两端均为精确原片边缘。不必先证明 \(F\) 自身的导数小。反之若这些 \(D_i^{\rm aux}\) 的平均有固定正下端，则 \(\eta\) 在相同提取上有一致正下端。用 SL3 和 SL19 对 \(T_i\) 低窗的投影，如 NG9，若以正概率只有 \(o(X(T))\) 个根落入某个固定低窗 \([0,t]\)（\(t>0\)），窗外的 \((1-T_i)\) 系数有正下端，等宽平移族也满足这一条件。

### 5.1　跨口随机表示的相对熵

以下允许稀有大值、私有辅助随机数、按给定余片选字典，甚至连续字典。给 \(A_*=a\)，令 \(\nu_a\) 仍为剩余片变量 \(G_*\) 的真条件律。对单位向量 \(\theta\) 以固定左标架识别各点切空间。记
\[
 C_\theta(U)=\theta^* Q_*(U)\theta/\beta.
\]
由 SL8、13 及 [NG20](math_tools/handoffs/2026-12-15/physical-native203/README.md)，每个只依 \(a\) 预定的单位向量满足
\[
              E_{\nu_a} e^{C_\theta/192}\le5/3 .\tag{SL27}
\]
简证为沿固定左方向走 \(t/\sqrt\beta\) 的乘积测地线，积 Haar 不变，作用二阶余项至多 \(12t^2\)。故 \(X=\theta\cdot s/\sqrt\beta\) 的条件 MGF 至多 \(e^{12t^2}\)，尾至多 \(2e^{-z^2/48}\)。用 \(C_\theta\le E[X^2\mid U]\) 的 Jensen 再积分尾即得。任一给定 \(a\) 下对与 \(G_*\) 无关的随机 \(\theta\) 仍然成立。

对每个 \(U\)，允许球面上非负有限测度 \(W_U\) 满足
\[
 J_*^*J_*\preceq\int\theta\theta^* W_U(d\theta),\qquad
 m(U)=\|W_U\|,\quad l=E m>0 .
 \tag{SL28}
\]
将 \(\pi(dU)W_U(d\theta)/l\) 记为 \(\mathbb Q\)。令
\[
 \begin{split}
 \mathcal I={}&D(\mathbb Q\ \Vert\
   \mathbb Q^{A_*}(da)\nu_a(dG_*)\mathbb Q(d\theta\mid a))\\
 ={}& E_{\mathbb Q^{A_*}}D(\mathbb Q^{G_*\mid a}\Vert\nu_a)
                  + I_{\mathbb Q}(\theta:G_*\mid A_*).
 \end{split}\tag{SL29}
\]
第一项是真原片经权 \(m\) 倾斜后，相对原余片条件律的成本。无须给余片边缘的改变另外计费。若联合有奇异部分，右端取无穷。对 SL27 取熵变分，SL25 得
\[
 \boxed{\quad
 l\,[\mathcal I+\log(5/3)]\ge
 \frac{q^2\eta^2}{192s_0(12N\delta_1+1)} .
 \quad}\tag{SL30}
\]
单个连续确定方向可能有无穷信息，故还要看替代表。若从 \(U\) 随机生成 \(j\) 行向量组成的矩阵 \(D\)，条件无偏 \(E[D\mid U]=J_*\)，则每行按其范数平方加权单位化，再按私币平均，给出 SL28 的一份合法表示，\(l=E\|D\|^2_{\rm HS}\)。这是平方凸性，行与行之间不需要独立。也允许把所有秩一项加起来作上包络，不要求无偏。

例如在每个 \(A_*\) 上只用至多 \(m_0\) 个预定单位方向，且 \(l\le C_1 q,\ m(U)\le C_2 q\)。则
\[
    l\,[\mathcal I+\log(5/3)]\le
       C_2 q/e+C_1 q\log(5m_0/3).
       \tag{SL31}
\]
确实，第一项乘 \(l\) 等于 \(E[m\log(m/E[m\mid A_*])]\)，至多 \(l\log(C_2 q/l)\)，后者至多 \(C_2q/e\)。条件方向信息至多 \(\log m_0\)。取 \(q\asymp T/g\)，\(g\asymp T^{-1/3}\)，\(s_0\) 固定，原速正失配要求**每个这样表示整组流的字典**满足
\[
                      \log m_0\ \ge c/g-O(1) .
                      \tag{SL32}
\]
只给 \(l\le C_1q\) 时，保留 SL29 的第一项即可。若把每个口的方向分别编码，即使口内方向表很小，恢复 \(J_*^*J_*\) 的口间交叉也可能要枚举各口方向的全部组合。SL32 不能直接套用在仅控制对角块的字典上。只给 \(\operatorname{rank}Q_*\le j\) 同样不能把 \(\theta\) 的信息费换成 \(\log j\)，因为子空间可以随实得片转动。

这里减少的是原速正失配时可用来解释它的表示类。未知项已经落实到固定真格上的协方差矩阵、单口 resolvent 的场和表示相对熵。还没有适用原史的这种低费表示。

## 6　合并核对及暂停位置

### 6.1　三路所用的算子

| 对象 | 实际改动 | 所得与必要限制 |
|---|---|---|
| SL4–6 | 给一张余片，先补观察值再重抽一处。可只补真实下一片 | \(N(I-R_A)\) 的 \(O_\eta(T)\) 低窗包含指数多方向。这个窗口比 \(O_\eta(g)\) 大 |
| SL16–22 | 所有外场先积分，只在一张片的口内用修改系数演化 | \(O_\eta(g)\) 低窗。修改的平均逆矩阵迹占比趋零，支撑方向本身允许显著减速 |
| [NG6–28](math_tools/handoffs/2026-12-15/physical-native203/README.md) 与 SL23–32 | 同上但用单位系数，辅助时间 \(s_0N\) | 静态热列方差加权的两侧电面力协方差若有统一上端，给同样的窄窗。相反的正失配要求跨口协方差或高代价的方向表示 |
| [DR3–27、45–56](math_tools/handoffs/2026-12-15/physical-repeat203/README.md) | 真四维场中只动一整根竖段，辅助时间 \(cN^2\) | 窄口两张单片名单相交。连续轨迹的单号保持另需读稍宽的带。全场所有边同时更新不在本结论内 |
| [ET4–9、35、47、68–77](math_tools/handoffs/2026-12-15/physical-thermal203/README.md) | 改物理周长或作真实空间移位，在两只口上比较条件核 | 从原臂换配看相隔很远的两口。整谱结论先按旧类取典型口，再作带权直和。每个口的两臂仍用真正的原作用积分 |

核对三处合并中的限序。

1. **热谱指数。** SL6、21 使用 SL3 的第一项时可保留原来的前缀和。按 NG59–61 用 \(1+\theta\) 阶 Hölder，再逐固定 \(\theta>0\) 后趋零，根数的下端可取 \(\exp(h_*T-o(T))\)，其中 \(h_*=A(4)-4A'_+(4)\)，\(A\) 是 AX1 的换轴首指数。在 AX59 的正曲率前提下 \(h_*>\lim (\log X(T))/T\)。这一步用右切线，即便若干首根同时过点，仍须按右侧最大的斜率，不能以各根平均斜率代替。
2. **原速名单。** 给单片余段时只用 QA2。DR9 的热流用一条额外的带形成试验，输出只读各自原片。若 \(\Lambda=cg=o(1)\)，取 \(\nu=\sqrt\Lambda+T^{-1/2}\)，则 \(D=O(\nu T+\sqrt T)\) 且 \(d_\Phi=O(\Lambda/\nu)\)。按 NG62–71，先删除大权方向投影过大的少量**输入**，多张时钟表只对原非负概率抽签。取 \(m_0\to\infty\) 充分慢，使 \(m_0D=o(T)\)、\(m_0\sqrt{d_\Phi}=o(1)\)。条件碰撞率在删去的质量外再乘标签个数，给 \(e^{o(T)}\) 的两张名单和 \(h_*T-o(T)\) 的条件信息密度下端。用名单的轻号事件在每个给定余段的边缘积上换底，不能由名单交集本身推出单个硬号稳定。若还条件于极薄带余段，则按 WN11 另需薄带消失。
3. **同一对口的谱。** ET71 的耦合只需在固定 \(T\) 预定很近的另一张物理片。ET72 用两端独立平均，先截 \(W_b=-N\log z_b\) 超过 \(DT\) 的尾，再缩热长邻域；保留每个重根空间的平移正交性。在两个独立余片上先做失率估计，然后用 ET4、7 把事件换回原余片联合分布。低类权不用于这个换底。单类核归一时，缩实邻域保证类权指数下端的指数小于 HS 误差的可用余量。最后在直和内，平方根权乘回各类；丢掉异类块的 HS 平方就是其原概率。ET75 比较的是降序概率列的一范数，既不把小概率误差乘以全谱秩，也不保证每个很小的根有相对误差上端。

### 6.2　反查及当前剩余项

* 紧致 \(U(1)\) 的平坦角、绕数和磁通量要另计。三色 Maxwell 的非零横模已由 NG58 直接以有限圆高斯求逆。\(x=Y\) 时 \(Y E\) 的连续极限为 \(2\pi\)，固定 \(Y\) 再使 \(x\) 增长时趋零。固定开窗有场强信号时不能套 SL3。自由正弦、余弦双模和裸格 \(O(\beta^{-1})\) 质量项均不给原物理隙。ET82 的高斯短臂上端允许质量趋零。
* 等边 Banks–Zaks 或热边界 \(\mathcal N=4\) 的共形可能性未由本轮的一般信息估计排除。物质行列式、换轴自旋结构及正热迹均须另核。把一条物理短边固定在 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界点时，短边除以 \(u_m\) 趋零，不在 SL1 同形状增长的提取中。
* NG29–57 的单变量链保留正传递与光滑作用，\(N\Delta_N/\sqrt\beta\) 趋于严格正常数。DR33–44 的变群模型保留局域性与双轴正性，却缺换轴短迹的一致上端。ET78–81 的逐面模型换轴有非实根。三者各否掉一种去掉前提的推理，没有构造满足全部原史前提的无隙反例。
* **暂停位置。** 若恢复，现有的直接分界是 SL25 左端能否在给定原场、保留所有交叉项下为 \(o(q^2/(s_0T))\)，或由 NG23、ET52、DR32 对相应真方向给物理上端。仍未证明完整原场固定长滞后的统一判别、低温费用上端或 Scale114 的有限纵长 32 条件。辅助谱根不能替代指定相的物理谱根。

### 6.3　复算和来源

各目录分别执行 `python3 -IB check.py --lean`，使用项目已有 Lean 4.32.0 与 Mathlib 缓存。脚本只读证明底座，不采样生产链。解包后从包根运行 `python3 -B replay-all.py` 可执行四份不依赖 Lean 缓存的检查。SL 复算包括 11,616 组有理标量、972 项正传递圆的条件谱和预测检查、78 个三球多项式密度的 Haar 四阶恒等式、540 组方向矩阵及 216 组带质量倾斜的方向熵。若把 SL17 的逆压缩换成直接压缩，有 62 组违反所需上端。Lean 审计只覆盖各文指定的标量式和有限和。

2026-12-21 使用同日 [Chat 侧稿件固定来源及复算记录](math_tools/handoffs/2026-12-15/physical-memory200/ASTRA.md)。本轮再查 GitHub 上 filling、schur、vertex、ward、feedback、sector 六支，固定提交均未改变。公开研究源沿用同日 48 小时缓存，未取新外部定理为前提。
