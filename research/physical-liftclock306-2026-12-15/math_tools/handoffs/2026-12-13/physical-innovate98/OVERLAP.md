# 总变差按一次幂进入低窗比较

## 1　原场输入和结论

本页只用 [WINDOW (W2)–(W5)](../physical-thick97/WINDOW.md) 中低窗的真实反射矩、单栏线性指数矩、同侧预测误差，以及原时间正转移。先选指定支撑相。若它在 \((0,g)\) 中有谱，取该页的真实有界厚带 \(V_i^\pm\)，令
\[
 X_i=V_i^-,\quad Y_i=V_i^+,\quad Z=X\cdot Y,\quad M\asymp R^3,\qquad
 b=C\log R+O(1),\quad C>0 .
\]
两条带的宽度 \(h\) 是常数。真律记作 \(P\)，同时在使用时按原路径读下列变量。

* 每栏在 \([-1,1]^M\) 内，\(\log E e^{u\cdot X},\log E e^{u\cdot Y}\le K\|u\|^2\)，可取 \(K=2\)。
* 同一批源在任意固定非负整数间隔 \(r\) 有 \(Q_r(V_i)\ge c_0 e^{-g_0r}\)，其中 \(0<g_0<g\)。平移副本的反射矩相同。
* 有两份 \(Z_\pm\)，分别只读正侧、负侧，由时间镜交换，各自的时间范围为 \(O(1+b)\)。取 \(K_R\ge1\)，
  \[
     P\{|Z-Z_\pm|>s\}\le 2\exp[-s^2/(1024 K_R M)] .                 \tag{O1}
  \]
  用普通棋盘版即可取 \(K_R=O((\log R\log\log R)^3)\)。用 [PAIR](../physical-thick97/PAIR.md) 还可取 \(O(1)\)。这里已把 (W5) 的空间平均乘回 \(M\)。

给一个概率 \(W\) 生成 \((L,X,Y)\)，在 \(W\) 下给 \(L\) 后两栏独立。允许连续的 \(L\)。若有共同次概率 \(D\) 满足
\[
 D\le W,\qquad D_{XY}\le P_{XY},\qquad
 D(1)=m=1-\eta,\qquad B=I_{D/m}(L:X,Y),
\]
则对每个固定 \(g_0<\gamma<g\)，存在 \(\eta_*>0\) 及 \(C_\gamma<\infty\)，使沿原提取的充分大盒及每盒所有充分深的细化，在 \(0\le\eta\le\eta_*\) 时都有
\[
 \boxed{\quad M e^{-\gamma b}\le
 C_\gamma\left(1+B+\sqrt{K_R M}\,\eta\sqrt{\log(e/\eta)}\right).\quad} \tag{O2}
\]
零乘对数取连续值。这里没有 \(C\gamma\le3/2\) 的要求。\(B\) 可以换成
\((I_W(L:X,Y)+h_2(\eta))/m\)，由按 \(dD/dW\) 接受的一位信息链式即可。
\(h_2\) 表示自然对数的二元熵。只要生成两栏原读数，不要求生成同侧预测器及其较宽支架。

## 2　先修整参考律的两个边缘

若 \(\eta=0\)，直接在 \(W=D\) 下用真边缘的线性熵变分及条件独立，得到
\(E_P Z\le4K B\)。由 (W2) 在 \(b\) 的下端已足够。以下取 \(0<\eta<1/16\)。

以两个投影测度之和为底，删去 \(dW_{LX}>2dD_{LX}\) 及 \(dW_{LY}>2dD_{LY}\)。每处的 \(W\) 质量至多 \(2\eta\)，因为在该处 \(W-D\) 相应的边缘大于 \(W\) 边缘的一半。分别限制 \(W,D\) 到共同保留集，记为 \(W',D'\)。于是
\[
 D'\le W',\qquad W'(1)\ge1-4\eta,\qquad D'(1)\ge1-5\eta .
\]
归一 \(F=W'/W'(1)\)。两处删取给 \(L\) 后是矩形，故 \(F\) 保留条件独立。
设 \(Q=D/m\)。由 \(F_{LX}\le 4Q_{LX}\)、\(Q_X\le P_X/m\) 得
\[
 \begin{split}
 B_X^F&=I_F(L:X)+{\rm KL}(F_X\Vert P_X)\\
 &\le {\rm KL}(F_{LX}\Vert Q_L\otimes P_X)
 \le \log4+4\{B+\log(1/m)+1/e\}.
 \end{split}                                                       \tag{O3}
\]
最后一步对 \(Q_{LX}/(Q_L\otimes P_X)\) 的对数取正部，其负部在 \(Q\) 下的积分至多 \(1/e\)。对 \(Y\) 同样。这里允许 \(W\) 原有奇异成分，也没有给 \(Q\) 假设原来的指数矩常数。

## 3　保留任意一小份时的点积费用

按 [REFINE §1–2](../physical-positive97/REFINE.md) 的补位构造，在 \(F\) 下给 \(L\) 分别从两栏独立增补随机位。取收紧版本的 \(\lambda=2\)。即使费用较大的一栏也可单独执行，所用引理只有一栏。令 \(\mathcal L\) 含两个历史，\(\mu=E_F[X\mid\mathcal L],\ \nu=E_F[Y\mid\mathcal L]\)。有
\[
 E_F(\|\mu\|^2+\|\nu\|^2)\le 8K(B_X^F+B_Y^F),\qquad
 \max\{\log E_F(e^{u\cdot(X-\mu)}\mid\mathcal L),
       \log E_F(e^{u\cdot(Y-\nu)}\mid\mathcal L)\}\le2K\|u\|^2 .    \tag{O4}
\]
的确，每栏历史的附加信息至多其 (O3) 费用，线性熵变分给出均值界。两套种子各只读本栏和原标签，故给全历史后两栏仍独立，一栏的历史不改变另一栏的后验。这一点只在 \(F\) 下使用。

在该扩展上写
\[
        Z=\mu\cdot\nu+N,\qquad
        N=(X-\mu)\cdot Y+\mu\cdot(Y-\nu).
\]
第一项先给 \(\mathcal L,Y\)，第二项给 \(\mathcal L\)，由 \(\|Y\|,\|\mu\|\le\sqrt M\) 及 (O4) 得
\[
       E_F|\mu\cdot\nu|\le C(B+1),\qquad
       P_F(|N|>s)\le4 e^{-s^2/(32KM)} .                            \tag{O5}
\]
常数可依赖固定 \(K\)。把 \(D'\) 及其任一次概率 \(D''\le D'\) 用同一历史核提升。若 \(a=(D'-D'')(1)\)，由 \(E_F N=0\) 和 \(W'-D''\) 质量至多 \(\eta+a\)，在 \(\eta+a\le1/2\) 时有
\[
 \int Z\,dD''\le C\left(B+1+\sqrt M\,(\eta+a)\sqrt{\log(e/(\eta+a))}\right).
                                                                    \tag{O6}
\]
这里用过一个简单尾积分。若 \(\Pr(|N|>s)\le C_1e^{-s^2/A^2}\)，对被原律支配、质量 \(q\) 的任一次概率，\(|N|\) 积分至多 \(C_2 A q\sqrt{\log(e/q)}\)。按 \(\min(q,C_1 e^{-s^2/A^2})\) 积分即可。(O6) 只对损失部分的残差 \(N\) 用这个界，均值项始终按 (O5) 整体支付。

## 4　用真场上的同侧门保住信号

在真路径和带标签的 \((L,X,Y)\) 之间只通过 \(X,Y\) 作条件扩展，使 \(D'\) 的路径投影受 \(P\) 支配。设
\[
    T=C_*\big[(B+1)/\eta+\sqrt{K_R M\log(e/\eta)}\big].
\]
选充分大的固定 \(C_*\)，由 (O5) 的 Markov 界和尾界，\(F\{|Z|>T/2\}\le2\eta\)。于是 \(P\{|Z|>T/2\}\le7\eta\)，(O1) 再给 \(P\{|Z_\pm|>T\}\le8\eta\)。用镜像的两个门
\[
        G_\pm=1_{\{|Z_\pm|\le T\}},\qquad G=G_-G_+ .
\]
在 (O6) 取 \(D''=G D'\) 的带标签边缘，则 \(a\le16\eta\)。在真余量 \(P-D'_{\rm path}\) 上，\(|ZG|\le T+|Z-Z_-|\)。余量质量至多 \(5\eta\)，用 (O1) 再作尾积分，得到
\[
      E_P Z G\le C\left[B+1+\sqrt{K_R M}\,\eta\sqrt{\log(e/\eta)}\right]. \tag{O7}
\]
门允许使用 \(D'\) 所在参考律从未生成的路径部分。用它限制 \(D'\) 时只能使用 (O6)，不把限制后的两栏当作条件独立。

下端先选大而固定的整数 \(r\)，使 \(c_0e^{-g_0r}\ge2e^{-\gamma r}\)。在每处正源乘上 \(G_+\)，负源乘上 \(G_-\)。各侧的整个布局（包括内部参数 \(b,T\)）锁定，只把两侧间隔从 \(b\) 改为 \(r\)。各侧门的失败概率不变，故新反射矩在距离 \(r\) 至少 \(2e^{-\gamma r}-16\eta\)。先取 \(\eta_*\) 足够小，此值至少为 \(e^{-\gamma r}\)。新源幅值至多一，时间范围 \(O(1+b)\)，由真实正转移的反射矩对数凸性，从零和 \(r\) 推至 \(b\)，得每处至少 \(e^{-\gamma b}\)。相加与 (O7) 比较即得 (O2)。全部步骤只用了原圆上真实格距的位移。

## 5　指数和反向标定

给两带的一份任意近似 \(Q^0\)，记总变差 \(\epsilon\)，共同信息 \(H=I(J:\text{两带})\)，剩余 \(d=I(\text{左带}:\text{右带}\mid J)\)。以相同的标签和两个条件边缘的乘积作 \(W\)。把真律按试后验补标签后，与 \(Q^0,W\) 一起取三份密度的最小值。其损失至多 \(\eta=\epsilon+\sqrt{d/2}\)，这里用 Pinsker。共同部分受 \(Q^0\) 支配，所以其归一后的 \(B\le(H+h_2(\eta))/(1-\eta)\)。三律的最小值若损失更小，可再等比稀释。于是若
\[
 H\le R^{\alpha+o(1)},\quad
 \epsilon+\sqrt d\le R^{-\beta+o(1)},\quad
 0\le\alpha<3,\quad\beta\ge0,
\]
且误差和 \(\epsilon+\sqrt d\to0\)，则
\[
 \boxed{\quad \Delta_\xi\ge C^{-1}\min\{3-\alpha,\ 3/2+\beta\} .\quad} \tag{O8}
\]
\(\beta=0\) 时若 \(d\) 仅为 \(R^{o(1)}\)，仍可在 \(\epsilon\to0\) 下用原 [FOLD (10)](../physical-positive97/FOLD.md)。证明 (O8) 时取严格低于候选值的 \(g\) 和上述 \(\gamma<g\)，比较幂次。若只有任意大盒、每盒任意深细化有这些上界也够。只读两带时必须能覆盖该见证的固定厚度。折叠的四端 [FOLD (9)](../physical-positive97/FOLD.md) 先逐侧生长两带，照用同一结论。

指数 \(3/2+\beta\) 对抽象阵列有直接标定。在 \(M=R^3\) 份独立公平二态热圆中取单份率 \(m_0\)，真实两片相关为
\[
        \theta_R=\frac{e^{-m_0 b}+e^{-m_0(R-b)}}{1+e^{-m_0R}} .
\]
若 \(C m_0=3/2+\beta,\ \beta>0\)，相对独立乘积的 \(\chi^2=(1+\theta_R^2)^M-1=O(R^{-2\beta})\)。一项乘积的误差 \(O(R^{-\beta})\) 足够。取一对端点符号作读数，它们的反射矩在固定正窗有质量。预测器可用零，因为此时点积均值 \(O(\sqrt M)\) 且其波动有 Hoeffding 界。该例只标定一般时间阵列中的指数，不具有原四维 Wilson 的全部空间构造。
