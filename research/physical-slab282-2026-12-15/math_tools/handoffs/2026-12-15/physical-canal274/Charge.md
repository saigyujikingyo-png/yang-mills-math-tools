# 失败闭集上的正测度

承接 [CNL1–5](README.md)、[CWL10](Wall.md)。本页在活动部分的任一合适的热支集上取一只非零正型泛函，给出局部可测的随机正测度 \(\mu\)。它只读短弧内的稠密窗失败闭集，满足
\[
\begin{aligned}
 &0\le\mu(D)\le1,\qquad
   \operatorname{supp}\mu\subseteq \mathcal K_L\cap D,\qquad
   \varphi_R(M_U\mu(D))>0,\\
 &\sum_{k=1}^N k^{-1}\varphi_R(|\widehat\mu(k)|^2)
                    \le C_1\Phi_N(p)\qquad (N\ge2).                \tag{CHG1}
\end{aligned}
\]
这里 \(D\Subset U\) 在水平真弧内部，\(l=|D|\in(0,1/2048)\)，角频率 \(\omega_k=2\pi k/4\)。闭集 \(\mathcal K_L\) 用 [LCV13–16](../physical-latticearc272/Cover.md) 的可数表约定。\(P\) 外令其为整圈。先在开段构造，再按短弧内所见的失败集投回，以便使用原来的两轴动量估计。

## 1　换底及正泛函

在 \(A P\) 内 \(V\subset C\) 且二范闭包相同。\(V\) 是 \(C\) 内的序理想，即 \(0\le v\le w,\ v\in C,\ w\in V\) 蕴含 \(v\in V\)。取正宽逼近 \(w_n\)，令 \(v_n=v\wedge(w_n)_+\)。型范数有界、二范趋 \(v\)，仍在相应的正宽限制内，取弱型聚点即可。\(R\) 像内也可用此论证。

在 \(RP\) 内对 \(S_C(1)\) 递归取非负最高本征向量 \(\phi\)，每次去掉其支集。取绝对值保持 \(R\) 像且不减正核二次型。每一支集约化 \(R\) 和 \(S_C(t)\)，因为自伴保正 \(T\) 满足 \(T\phi=c\phi,\ \phi\ge0\) 时，非负输入中被 \(n\phi\) 控制者不漏出该支集，截断逼近即可。\(S_V(t)\) 由核序也约化这些支集。这样得到的支集覆盖 \(RP\)，否则正时热步在剩余空间有正范数，与已选互相正交诸列及紧性矛盾。它们还覆盖 \(AP\)，因剩下的支集投影与 \(R\) 对易且在 \(R\) 上为零，用 LZG4。支集投影约化继承型，逐块部分和按型范数收敛。

固定一块，令 \(a\) 为 \(\phi\) 的能量，\(\|\phi\|_2=1\)，换到底 \(dm=\phi^2d\rho_0\)，其中 \(\rho_0\) 是热空间函数格的底测度。以 \(1\) 记 \(\phi\) 换底后的像。以下用**完整支集**上的算子，保留 \(R\) 的约化性。
\[
 A_c=H[C]-a,\quad A_v=H[V]-a,\qquad
 T_s=e^{-sA_c},\quad S_s=e^{-sA_v}.                              \tag{CHG2}
\]
算子记号中已作换底。\(T_s1=1,\ 0\le S_s\le T_s\) 为核序，故 \(A_c,A_v\ge0\)。记 \(Q_c=\operatorname{Dom}\sqrt{A_c}\)，型范数含二范。设 \(p\in Q_c^*\) 在非负列上非负，非零且在小域 \(V\) 上消失。按 \(A_c\) 谱展开，重根合并，定义
\[
 \Phi_N(p)=\sum_{\alpha\ge0}\frac{\|p_\alpha\|^2}{1+\alpha}
                  \log(2+\min(N,\alpha))=o(\log N).              \tag{CHG3}
\]
最后一步用型对偶可和性逐项支配。正泛函有 \(p(1)>0\)，因有界型向量足以判零。确实 \(T_s\) 是对称保常数正核，截断不增型能量，由成对差平方积分后取热差商得到。故截断向量弱型收敛到原向量。

**取到固定本征列。** 若 \(\mathcal E\) 失败，至少一块有 \(1\notin V\)，否则序理想性和截断逼近给 \(C=V\)。令 \(\Pi_\gamma\) 为 \(A_v\) 的能量投影。\(0\le\Pi_01\le1\) 由 \(S_s1\) 送 \(s\to\infty\) 得出，且 \(\Pi_01\ne1\)。取最小 \(d>0\) 使 \(\Pi_d1\ne0\)。由
\(e^{sd}S_s(1-\Pi_01)\to\Pi_d1\)
得 \(\Pi_d1\ge0\)。归一为 \(g\)，则 \(g\) 在换底后的 \(R\) 像内，\(\langle 1,g\rangle>0\)。取
\[
 p=(d-A_c)g=\lim_{h\downarrow0}h^{-1}(T_h-S_h)g\quad\text{于 }Q_c^* .
                                                                    \tag{CHG4}
\]
收敛由 \(|(e^{-h\alpha}-e^{-hd})/h|\le|\alpha-d|\) 和型能量可和。核序给 \(p\ge0\)，两型在小域内一致给 \(p|_V=0\)，又 \(p(1)=d\langle1,g\rangle>0\)。换回即所需 \(H[V]\) 固定非负本征列，能量 \(\lambda=a+d\)，并有 \(\Phi_N(p)\le C_2 F_g(N)\)。未假设 \(g\in\operatorname{Dom}A_c\)。

## 2　平稳开路径

取以 \(m\) 起步、核为 \(T_t\) 的平稳开路径。每个正间隔的通过、失败附上标记，分别用 \(S_t,T_t-S_t\)。两者均为非负核，细分时两小段都通过等价整段通过。于是一路上的可数稠密时间表和标志有相容律。可在可分表示上构造，只取热基、换底函数、各可数时刻核的坐标生成的概率空间即可。固定端点不被失败集命中，由 \(S_t1\to1\) 二范连续及缩窗得到。以下积分只需沿可数网作均方极限，不假定连续样路。

取 \(f_h=T_h p\ge0\)。\(T_h\) 由二范映入型域，保正，故此为二范函数。\(f_h\to p\) 于型对偶。对 \(D\) 上连续测试函数 \(q\)，令
\[
 \Lambda_h(q)=\int_D q(s) f_h(X_s)\,ds .
\]
若 \(f=f_h-f_k\)，由平稳性和自伴性
\[
 \mathbb E|\Lambda_h(q)-\Lambda_k(q)|^2
 \le 2l\|q\|_\infty^2\int_0^l\langle f,T_s f\rangle\,ds
 \le C_l\|q\|_\infty^2\|f\|_{Q_c^*}^2 .                         \tag{CHG5}
\]
在可数稠密连续函数表（含常数）上取公共几乎处处收敛子列，正性和总质量给出有限正测度 \(\Lambda\)。其期望质量为 \(l p(1)>0\)，均值测度是弧长的常数倍，故固定端点无原子。

给定内部有理子段 \([u,v]\) 全通过的事件 \(E\)，对内部 \(s\) 有
\[
 0\le\mathbb E[1_E f_h(X_s)]
     =\langle S_{s-u}1,f_h S_{v-s}1\rangle
     \le\langle S_{s-u}1,f_h\rangle\longrightarrow0 .
\]
在紧内段上一致成立，因为 \(S_{s-u}1\in V\) 且 \(Q_c\) 范数一致有界。对紧内置测试函数取极限，再数可列个子段，得 \(\Lambda\) 支在开路径的失败闭集。

## 3　Fourier 控制

对 \(k\ge1\)，令 \(\zeta=\alpha+i\omega_k\)。CHG5 及分段积分给
\[
\begin{aligned}
 \mathbb E|\widehat\Lambda(k)|^2
   &=\sum_\alpha\|p_\alpha\|^2\,2\Re
       \left(\frac l\zeta-\frac{1-e^{-l\zeta}}{\zeta^2}\right),\\
 0\le 2\Re\left(\frac l\zeta-\frac{1-e^{-l\zeta}}{\zeta^2}\right)
   &\le\frac{2l\alpha+4}{\alpha^2+\omega_k^2}.
\end{aligned}                                                       \tag{CHG6}
\]
下界来自正核 \(e^{-\alpha|s-t|}\)，例如 \(\alpha>0\) 时用平移的 \(1_{t\ge0}\sqrt{2\alpha}e^{-\alpha t}\) 作 Gram，零时用常数。固定 \(k\) 右端可按型对偶支配。加权求和时在 \(k=1+\alpha\) 切开，前段只付一次调和和，后段用 \(k^{-3}\)，故
\[
  \sum_{k=1}^N\frac{\mathbb E|\widehat\Lambda(k)|^2}{k}
                  \le C_l'\Phi_N(p).                             \tag{CHG7}
\]

## 4　投回本来的单墙律

沿 CWL10，给 \(M_U\) 后有限标志律对开路径律有下列支配。起终状态记 \(x,y\)，回程权
\[
 W(x,y)=\frac{e^{-a|U|}}K\,
       \frac{(RB_{4-|U|})(y,x)}{\phi(x)\phi(y)}.                 \tag{CHG8}
\]
开路径带此权的标志律受 \(\varphi_R(M_U\,\cdot\,)\) 支配。证时先取含两端的有限网，所有标志段按 CWL10 展开成通过或失败核，均保正。从迹中只留本支集部分，换底即 CHG8。其他支集亦给非负数。有限布尔表推至可数表用单调类。开路径两端对底乘积绝对连续，且在同一原热理想，因为所有段保原热理想。该理想活动，由 [XMA9 后](../physical-crossmesh273/Axes.md) 的正回程，\(0<W<\infty\) 开路径几乎处处。未把端点无条件独立或把支集误当成单只原热理想。

令 \(\mathcal Z\) 只记短弧 \(D\) 内的失败闭集，用可数内置小弧读出。取 \(c>0,L<\infty\) 使开路径上 \(E=\{W\ge c,\Lambda(D)\le L\}\) 内期望质量仍正。开路径在 \(\mathcal Z\) 上的测度 \(c\,\mathbb P(E,\cdot)\) 受原 \(\varphi_R(M_U\,\cdot\,)\) 支配，后者受原 \(\varphi_R\) 支配。把
\[
        (c/L)\,\mathbb E[1_E\,1_{\{\mathcal Z\in dz\}}\Lambda(ds)]
\]
对 \(\varphi_R(\mathcal Z\in dz)\) 取核密度，记为 \(\mu(z,ds)\)。其总质量至多一，支在对应闭集，且 \(\varphi_R(M_U\mu(D))>0\)。最后一项是因为总质量正的集合被 \(c\,\mathbb P(E,\cdot)\) 赋正质量。按条件 Cauchy 有
\[
 \varphi_R(|\widehat\mu(k)|^2)
    \le(c/L^2)\mathbb E[1_E|\widehat\Lambda(k)|^2].
\]
结合 CHG7 得 CHG1。\(W\) 仅用来证明支配，最后的选择核不读开路径或外部标志。这样可以直接应用 XTH9 的严格局部读数估计。
