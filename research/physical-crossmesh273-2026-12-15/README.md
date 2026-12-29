# 第 273 轮　把两次加密放在同一批场上

2026-12-29，式号 XMS。[两轴型域](math_tools/handoffs/2026-12-15/physical-crossmesh273/Axes.md) · [随机闭集](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md) · [最低热分量](math_tools/handoffs/2026-12-15/physical-crossmesh273/Lowest.md) · [复算](math_tools/handoffs/2026-12-15/physical-crossmesh273/check.py) · [有限引理](math_tools/handoffs/2026-12-15/physical-crossmesh273/Audit.lean) · [输入](math_tools/handoffs/2026-12-15/physical-crossmesh273/INPUT.md)

**一次逆对数量级的检验就够判定两种型域相等。** 给每条正长弧，有两种施加连续约束的做法。一种先要求整条弧上稠密窗通过，再取有限能量向量。另一种在弧上每个固定点分别要求能按型范数逼近正宽条件。若两者有差，在活动部分每条正长弧上两者都不可比。此时第二次加密必增加通过质量。对新增的样本，第一轮在窗内的失败集没有孤立点，却只有零对数容量。下文给出必要的缩宽速率。另见 [XLM4–5、25–29](math_tools/handoffs/2026-12-15/physical-crossmesh273/Lowest.md)，整圈和单点标签只要有差，最低首能的部分通过分量中至少一只的短时热迹不可积。

## 1　原史、热空间与结论

沿 [LAC §1](math_tools/handoffs/2026-12-15/physical-latticearc272/README.md) 及 [XMA1–2](math_tools/handoffs/2026-12-15/physical-crossmesh273/Axes.md)。四维各向同性基本 \(SU(2)\) Wilson 原史，正边概率 Haar，每正面一次，真时间键全积，普通 Gauss 全迹，同一指定相传递。普通 S1 全尾有界支，在标准空间 \(4,8,32\) 用单位热概率 \(p\) 及 \(X=(\sum p_j^2)^{-1}\)，有 \(X=O(1),\ X\sum p_j(Xp_j-1)^2=O(1)\)。另用 DAP10 正峰、横首 BU28。长度单位 \(2^j u_0\)。本文两轴取相同实际步列，四边 \((4,4,8,32)\)。每批先固定有限布局、相容整步和正隙，在共同晚外盒内各取充分细格，再升物理层作同一保热尾星限。其后的密网、缩宽、型闭包及 Fourier 截尾均不回填成随原格变化的同一套网。

固定横首参考 \(i\)。记 \(\mathbb S=\mathbb R/4\mathbb Z\)，\(B_t=e^{-tH}\)，\(K=\operatorname{Tr}B_4\)，\(Q=\operatorname{Dom}\sqrt H\)，型闭包用平方范数 \(\|v\|^2+\|\sqrt H v\|^2\)。\(S_Y(t)\) 为在型闭子空间 \(Y\) 上的限制热步，在二范闭包的正交补上置零。\(R\) 为首部投影，活动部分 \(A\) 是 \(R\xi_j\ne0\) 的热理想之和。\(E_U,L_U\) 分别是单行检验和稠密窗，沿用薄窗的开闭端点约定。\(P=P_4^0,\ J=L_{\mathbb S}\)。以下主张在 \(RP\ne0\) 下，若 \(RP=0\)，活动部分 \(P\) 已经为空。在 \(R\) 上写
\[
 \varphi_R(D)=K^{-1}\operatorname{Tr}(R D B_4).
\]
实格换轴用共同的 \(R\) 实现。全体活动理想只在判零时用 [LZG4](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 读回。

对全宽 \(\delta\) 中心 \(x\) 的闭弧 \(I_\delta(x)\)，以及任一正长闭弧 \(U\) 置
\[
\begin{aligned}
 V_\delta(x)&=Q\cap\operatorname{ran}E_{I_\delta(x)},&
 V(x)&=\overline{\bigcup_{\delta>0}V_\delta(x)}^Q,\\
 D_U&=Q\cap\operatorname{ran}L_U,& W_U&=\bigcap_{x\in U}V(x),\\
 C&=\overline{\bigcup_{\delta>0} D_{I_\delta(0)}}^Q,&
 M_U&=\operatorname{proj}\overline{W_U}^{\,2}.
\end{aligned} \tag{XMS1}
\]
写 \(E\) 时取弧的开内部。\(M_U\) 是支集投影。在活动部分有
\[
 E_U^{\rm loc}\le L_U\le M_U\le P,\qquad
 \overline{D_U}^{\,2}=\operatorname{ran}L_U,\qquad V(0)\subset C .
 \tag{XMS2}
\]
首项为所有有限剖分的段检验之积的上确界。依次用 XTH2、XMA14、XMA1、XMA5 及 XMA13。第一处包含与第二处包含测的是不同差额。

令
\[
 s_b(\delta)=K^{-1}\operatorname{Tr}
       R\left(S_C(b)-S_{D_{I_\delta(0)}}(b)\right)B_{4-b}
                  \downarrow0\quad(\delta\downarrow0).
 \tag{XMS3}
\]
此处 \(0<b<4\) 先定，单调性是支集限制的核序。则
\[
 \boxed{\begin{aligned}
 &\text{存在 } b_j\downarrow0\text{，对每个固定 }j,\
   \liminf_{\delta\downarrow0}\log(1/\delta)\,s_{b_j}(\delta)<\infty\\
 &\hspace{25mm}\Longrightarrow\quad
       AD_U=AW_U\quad\text{对每一正长闭弧 }U\text{，包括满圈。}
 \end{aligned}} \tag{XMS4}
\]
没有假设沿同一缩宽列。另一方向的逆否式中，每个充分小的固定 \(b\) 都有**极限**为正无穷。对照 [XTH2–3](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md)，第一处包含要用 \(V_\delta\) 和 \(V\) 的迹差，且要下极限等于零，因当时尚不能排除孤立点。

## 2　第二次加密的原事件

以 \(t\) 为竖直、\(x\) 为水平，水平行用上标 \({\rm h}\)，竖直行用 \({\rm v}\)。先把 \(U\) 取为水平真弧，在竖直方向以零为中心取短闭弧 \(I_\epsilon(0)\)。所有待用支架在两轴都留一道公共正隙。按 [XTH5–7](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md) 用同一份主控原史和共同非负首部实现，得质量至多一的可数事件律 \(\nu_R\)。取 \(U\) 内含端点及二进网的可数稠密表 \(Z\)，下文的小弧亦各取这样的表。定义实际事件
\[
 \mathcal B_\epsilon=\bigcap_{z\in Z}
         \{L^{\rm v}_{I_\epsilon(0)}(z)=1\},\qquad
 \mathcal B=\bigcup_{\epsilon\downarrow0}\mathcal B_\epsilon .
 \tag{XMS5}
\]
并沿预定的可数减宽列。按 XTH6、LAC11 有
\[
        \{L_U^{\rm h}(0)=1\}\ \subset\ \mathcal B
                   \quad(\nu_R\text{ 几乎处处}).                  \tag{XMS6}
\]
理由是在竖直行用 \(E\) 作同样的交并恰是左端事件，而对每份固定宽度、固定位置的竖直读数 \(E\le L\)。只交可数多个同向判零结果。这里没有交换任意位置的交与任意宽度的并。

若 \(b=|U|\)，从竖直行的转移直接算得
\[
 \nu_R(\mathcal B_\epsilon)
    =K^{-1}\operatorname{Tr}R S_{D_{I_\epsilon(0)}}(b)B_{4-b},
 \qquad
 \nu_R(\mathcal B)=\varphi_R(M_U).
 \tag{XMS7}
\]
前式按 XTH5 及网乘积，后式由 XMA4 在 \(h=\epsilon\) 送零，亦可用 XMA15。因而 \(\nu_R(\mathcal B\setminus\mathcal B_\epsilon)=s_b(\epsilon)\)。

还能把这份总量检验提升到同方向的所有局部乘子。若 \(Y\) 为零号水平行 \(E,L\) 的有界柱函数，允许严格内置支架外另留正余量，则
\[
 \boxed{\nu_R(1_{\mathcal B}Y)=\varphi_R(M_U Y).}                 \tag{XMS8}
\]
右边 \(Y\) 表示相应的乘子。证明先把此行向下平移固定 \(u>0\)，留 \(\epsilon<2u\)，且 \(u\) 比各公共余量小。在 XMS5 的交只取有限非空表 \(Z_m\)。对每个 \(z\) 套换轴后的 XTH6，先取有限交，再把各自水平小段的全宽取为同一个 \(\delta\downarrow0\)。于是交事件写成
\[
 \bigcup_{\delta\downarrow0}\ 
 \bigcap_{y\in I_\epsilon(0)\ {\rm 表}}
 \bigcap_{z\in Z_m}\{E^{\rm h}_{I_\delta(z)}(y)=1\}.
 \tag{XMS9}
\]
有限 \(Z_m\) 才允许上式的共同宽。横行看每个 \(y\) 上是同一墙的对易事件，固定 \(\delta\) 下先沿 \(y\) 加密，给型域 \(\cap_{z\in Z_m}V_\delta(z)\)。缩 \(\delta\) 用 XMA3 得 \(\cap_{z\in Z_m}V(z)\)。再增 \(Z_m\) 至稠密，得 \(W_U\)。于是平移后的左边为
\[
 K^{-1}\operatorname{Tr}R Y B_{u-\epsilon/2}
            S_{W_U}(\epsilon) B_{4-u-\epsilon/2}.
\]
所有这些正隙固定后过限，两条空程提供热尾。送 \(\epsilon\downarrow0\) 得 \(M_U\)，最后 \(u\downarrow0\) 用原柱函数的同向二范连续性和正长回程。这证明 XMS8。用有界柱函数逼近可数表的有界可测函数亦成立。证明 XMS4 只需 XMS6–7。

## 3　同一批场的额外失败点

在通过 \(P\) 的水平行上，以 \(\mathcal K_L\) 表示 [LCV13–15](math_tools/handoffs/2026-12-15/physical-latticearc272/Cover.md) 中稠密窗的失败闭集，以 \(\mathcal K_E\) 表示 XTH4 的单行局部失败闭集。两者皆从可数表读出，且 \(\mathcal K_L\subset\mathcal K_E\)。按 [LLP2–3](math_tools/handoffs/2026-12-15/physical-latticearc272/Gaps.md)，第一只闭集几乎处处无孤立点。该结论在 \(\varphi_R\) 仍成立，因为对与 \(R\) 对易的乘子事件，带 \(R\) 的单行质量不超过全表质量。每个固定点均几乎必避开 \(\mathcal K_L\)。XMS8 用 \(Y=P\) 时，\(P\) 可由窗缩至内点近似，故 \(\mathcal B\) 上第一行通过 \(P\)。也可先由 XMS6–7 在内小弧判定。

设有一条弧的活动域不等。由 [XMA10–15](math_tools/handoffs/2026-12-15/physical-crossmesh273/Axes.md)，对每条正长真弧 \(U\) 都有
\[
 \nu_R(\mathcal B,\ L_U^{\rm h}(0)=0)
 =\varphi_R(M_U-L_U)>0 .                                           \tag{XMS10}
\]
于是有一条足够短的闭弧 \(D\Subset U\)，满足 \(|D|<1/2048\)，在上述事件的一份正质量内，\(\mathcal K_L\) 命中 \(D\) 的内部，从而在 \(D\) 内有无穷多个点。以下固定 \(U\) 和 \(D\)。用可数小弧从内覆盖和 XMS5，此事在各充分小的固定 \(\epsilon>0\) 上与 \(\mathcal B_\epsilon\) 同时成立的质量均为正。

在 \(I_\epsilon(0)\) 的表内每个水平行 \(y\) 取自己的 \(\mathcal K_{L,y}\)。在 \(D\Subset U'\Subset U''\Subset U\) 记
\[
 C_*=\overline{\bigcup_{y\in I_\epsilon(0)\ {\rm 表}}(\mathcal K_{L,y}\cap U'')}.
\]
用 \(C_*^{+\delta}\) 表示开 \(\delta\) 邻域。有
\[
 \boxed{\int 1_{\mathcal B_\epsilon}\,|C_*^{+\delta}\cap U'|\,d\nu_R
            \le |U'|\,s_\epsilon(4\delta).}                         \tag{XMS11}
\]
固定 \(x\in U'\)，把该列添入 \(Z\) 不改变 \(\mathcal B_\epsilon\) 的质量，这是竖直行同向二范连续性。若 \(\mathcal B_\epsilon\) 通过，则在 \(x\) 有 \(L^{\rm v}_{I_\epsilon(0)}(x)=1\)。按两轴互换的 XMS6，它属于
\(\cup_{\eta\downarrow0}\cap_{y\in I_\epsilon(0)\ {\rm 表}}\{L^{\rm h}_{I_\eta(x)}(y)=1\}\)。
但若 \(x\in C_*^{+\delta}\)，某个表内 \(y\) 使全宽 \(4\delta\) 的那项失败。由 XMS7，两份交事件在取并前后的质量之差恰为 \(s_\epsilon(4\delta)\)。逐个固定 \(x\) 比较后，对原来由可数表给出的闭集距离用 Fubini。没有断言所有 \(x\) 同时成功。

**何以能用 XTH 的 Fourier 界。** [XTH9–16](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md) 的局部函数证明只用每只决定闭集的小弧事件有同一稍扩支架内的单墙强实现、在原热迹中满足小框动量界，以及平移协变。这里 \(L\) 也满足，分别由 LAC8、LSP15–17 的原框证明、LNC1–5 给出。XTH11–12 的时间差估计用同一组正热步及 \(R\) 内热基，没有用定义闭集的是 \(E\) 还是 \(L\)。因此替换成 \(\mathcal K_{L,y}\)，并把原 XTH8 换成 XMS11 后，任一支在 \(D\) 内、由该闭集选择的质量至多一的非负测度 \(\mu\)，只要其质量在 \(\mathcal B_\epsilon\) 上积分为正，就有
\[
 m^2\le C_1 |U'|\,s_\epsilon(4\delta)
       \left(1+\sum_{n=1}^{\lfloor1/\delta\rfloor}
                        \frac{\varphi_R(|\widehat\mu(n)|^2)}{n}\right).
 \tag{XMS12}
\]
这里先作支在小平移上的光滑均值，再在 \(I_\epsilon(0)\) 内对足够短的正时间段平均，\(m>0\) 为平均后质量与 \(1_{\mathcal B_\epsilon}\) 的配对。时间平均可预先选有理段长。改变选择而保持总质量函数时，\(m,C_1\) 固定。没有对 \(\mathcal B_\epsilon\) 后的条件律使用热平稳性。

于是 \(\mathcal B\) 上 \(\mathcal K_{L,0}\cap U\) 的每个紧内子集具有零对数容量。否则仿 XTH16–17，先固定一条紧内小弧和能量上界，在正质量集选有界对数能量的概率测度，XMS12 的括号有界，矛盾。另一方面，取 \(\mathcal K_{L,0}\cap D\) 有无穷多点时任选 \(k\) 个不同点各放 \(1/k\) 质量，其余情形置零。总质量函数对 \(k\) 不变。XTH15 的调和和除以 \(\log(1/\delta)\) 后趋于该无穷事件的单行质量除以 \(k\)。对每个固定 \(k\) 先取下极限，最后 \(k\to\infty\)，得
\[
 \boxed{\lim_{\delta\downarrow0}
             \log(1/\delta)s_\epsilon(\delta)=+\infty
       \quad\text{对每个充分小的固定 }\epsilon>0 .}                \tag{XMS13}
\]
这就证明 XMS4。逆对数的系数无须很小。剩下的零容量闭集可能是完美集，不能以无孤立点这一性质单独排除。

## 4　只查一只固定限制算子的谱尾

把 XMS3 的第二项按 XMA4 换轴，第一项按 XMS7。就同一 \(U\) 及 \(b=|U|\)，
\[
 s_b(\delta)=K^{-1}\operatorname{Tr}R
       \big(M_U B_4-S_{W_U}(\delta) B_{4-\delta}\big).
 \tag{XMS14}
\]
现在随 \(\delta\) 变化的只有热时。取 \(R\) 内原热基 \((\phi_j,\mu_j)\)，及 \(RM_U\) 内限制到 \(W_U\) 的热基 \((g_l,\lambda_l)\)。记
\[
 p_{jl}=|\langle\phi_j,g_l\rangle|^2,\quad
 \sigma_b=K^{-1}\sum_{j,l}e^{-4\mu_j}p_{jl}\delta_{\lambda_l},
 \qquad m_b(t)=\sigma_b((t,\infty)).
 \tag{XMS15}
\]
总质量是 \(\varphi_R(M_U)\le1\)。这里的权用原热指数；改用 \(e^{-4\lambda_l}\) 会强行抹掉高频。令
\(C_2=K^{-1}\sum_j\mu_j e^{-2\mu_j}<\infty\)。逐项展开，\(0<\delta\le2\) 时
\[
\begin{aligned}
 0&\le\int(1-e^{-\delta\lambda})d\sigma_b(\lambda)-s_b(\delta)\\
  &=K^{-1}\sum_{jl}p_{jl}e^{-\delta\lambda_l}
                        (e^{-(4-\delta)\mu_j}-e^{-4\mu_j})
       \le C_2\delta,\\
 (1-e^{-1})m_b(1/\delta)-C_2\delta
 &\le s_b(\delta)\le\sqrt\delta+m_b(1/\sqrt\delta).
\end{aligned} \tag{XMS16}
\]
第二行用 \(\sum_l p_{jl}\le1\)，末行分别只留高频及在中间切开。由此 XMS4 前提等价于
\[
 \exists\, b_j\downarrow0\ \ \forall j,\qquad
            \liminf_{t\to\infty}(\log t)m_{b_j}(t)<\infty .
 \tag{XMS17}
\]
只要上述弧各有有限对数矩 \(\int\log(2+\lambda)\,d\sigma_{b_j}<\infty\) 即够，且此时下极限为零。反之，在活动域不可比时每个充分短的固定弧都有
\[
 \boxed{\displaystyle
  \lim_{t\to\infty}(\log t)m_b(t)=\infty,\qquad
  \sum_j e^{-4\mu_j}
    \big\|\sqrt{\log(2+H[W_U])}\ M_U\phi_j\big\|^2=\infty.}       \tag{XMS18}
\]
超出定义域时相应范数按无穷处理。没有从总和发散推出某个给定 \(j\) 的单项发散。

**独立的整圈检验。** XMA17 给出 \(P\) 到 \(J\) 无差额等价于没有任何分裂热理想，允许在全表或活动表各自判定。XLM5、25–29 在全表使用整圈插入，若确有分裂，最低首能的一批分裂理想中至少一只的原热迹在零附近不可积。XMS18 问的是固定位置约束下的热谱重叠，所用谱测度不同。即使 XMS17 成立，得到的也是两域相同，不自动推出 \(P=J\)。

## 5　边界及下一问

本轮没有证明真实提取在 XMS17 过线，也未把零对数容量等同于空集。两向读法和紧热尾本身未排除紧致 \(U(1)\)、三色 Maxwell、四维共形或有限热盒临界情形。辅助正方形不传送到固定截面纵长无穷的能量上端。未给原四维低温费用或相隙。下一问是能否用真作用控制 XMS15 的限制谱尾，或直接构造一条弧上的任一方向型域包含。
