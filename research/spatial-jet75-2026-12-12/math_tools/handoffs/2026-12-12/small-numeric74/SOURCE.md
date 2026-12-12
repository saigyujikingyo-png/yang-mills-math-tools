# 次标量的整轴原环及相邻时距读数

## 1　真标量跃迁

仍用 [RADIAL](RADIAL.md) 的单位叉积，标量真空波与次标量波分别写成 \(u_g,u_s\)，\(S=|Y|^2,\ q=2Q_c\)。有
\[
 \begin{aligned}
 1.6795122729331&<|\langle u_s,S u_g\rangle|<1.6795122729354,\\
 1.4419337477309&<|\langle u_s,q u_g\rangle|<1.4419337477329,\\
 2.6071848873721&<\sigma_g(q):=\|(q-\langle q\rangle_g)u_g\|<2.6071848873724,\\
 .3058770919974&<|\langle u_s,q u_g\rangle|^2/\sigma_g(q)^2<.3058770919983 .
 \end{aligned}                                                        \tag{S1}
\]
关键恒等式是
\[
 [h,S]=-2(Y\cdot\nabla+9/2),\quad [h,[h,S]]=-4h+6q,\quad
 6\langle u_s,q u_g\rangle=(e_s-e_g)^2\langle u_s,S u_g\rangle .         \tag{S2}
\]
第二式由四次齐次性，第三式在两个正交的真本征波之间取配对。只用主波时，因 \(\|u_i-w_i\|\le a_i+a_i^2\)，未经修正的配对 \(\langle w_s,S w_g\rangle\) 的误差至多
\[
 (a_s+a_s^2)\|S w_g\|+(a_g+a_g^2)\sqrt{r_{4,s}} .
\]
这已经给 \(1.4419333<|\langle u_s,q u_g\rangle|<1.4419342\)，再用 [第 72 轮 (25)](../small-numeric72/OVERLAP.md) 的真空方差得投影占比在 \((.305,.307)\)。

对更窄的 (S1)，使用 [source.py](source.py) 与 [transition.txt](transition.txt)。逐次在 [EXTRA (X1)](EXTRA.md) 取
\[
 (w,y)=(w_g,S w_s),\quad(w_s,S w_g),\quad(w_g,q^2 w_g).
\]
三次均令 \(\nu=\langle w,y\rangle\) 精确取值，所得
\[
 |\langle v,y\rangle-c_y|\le \varepsilon_*
       =|\nu|a^2+a\|E_y\|+\delta\|x\|.
\]
前两项取相同方向的配对次序，记各结果为 \(c_g,c_s\) 与误差 \(\varepsilon_g,\varepsilon_s\)。于是
\[
 \left|\,\sqrt{(1-k_g)(1-k_s)}\langle u_s,S u_g\rangle
       -(\langle w_s,S w_g\rangle-c_g-c_s)\right|
       \le \varepsilon_g+\varepsilon_s+X_gX_s.
\]
左边系数至少为 \(1-a_g^2-a_s^2\)。代码中若 \(W_i\) 是未归一主波，\(n_i=\|W_i\|^2\)，原始向量为 \(y=Y_*/(d\sqrt{n_j})\)，就将 \(Y_*\) 沿 \(W_i\) 投影后取整数公共分母。辅助 \(x\) 的分母同样使用 \(\sqrt{n_j}\)，故中间线性配对除以 \(\sqrt{n_i n_j}\)，残差范数除以 \(\sqrt{n_j}\)。这样即使两列的整数单位差别很大也能用 (X1)。

对第三项名义值 \(b=\|q w_g\|^2-2c_y\)，由 \(\Delta Q_c=4S\) 及分部积分，
\[
 \|q v_g\|^2\le4(\|h v_g\|^2+2\|r v_g\|^2)
       \le 4((\sigma_g^{\rm res}+5a_g)^2+2X_g^2).
\]
这里 \(\sigma_g^{\rm res}=\|(h-\mu_g)w_g\|\)。第一步展开 \(\|h v_g\|^2\)，动能平方及 \(\int Q_c|\nabla v_g|^2\) 非负。
所以 \(|\|q u_g\|^2-b|\le(2\varepsilon_*+\|qv_g\|^2+|b|a_g^2)/(1-a_g^2)\)。扣去 \((2e_g/3)^2\) 就得到真空方差。由 (S2) 逐项作有理包络即证 (S1)。

## 2　中心中性的真读数

取 [第 73 轮 LARGE (L1)–(L3)](../small-numeric73/LARGE.md) 的 \(R_i,b_i\) 及原张量源
\[
 F_E=\sqrt2(R_1-R_2),\quad F_{T_2}=\sqrt2\,b_1\cdot b_2,\qquad
 F_s=R_1+R_2+R_3 .
\]
\(R_i\) 是两条整轴有向 holonomy 的群交换子半迹从 1 的差，除以 \(L^4\kappa^4\)。\(F_s\) 在原格上精确为立方不变标量，故与五维簇的两种非平凡等型都正交。按 [整轴极限](../spatial-well71/READOUT.md)，
\[
 F_s\longrightarrow \tfrac12\sum_{i<j}|[x_i,x_j]|^2
                        =2^{2/3}q(Y)/2 .
\]
有限高矩及真实谱簇的矩阵元均按该读数收敛。因而 \(F_s\) 去真空均值后归一，其对实际 \(0'\) 投影的范数平方趋于 (S1) 最后一行。此推导使用整轴环，环的格支撑随 \(L\) 变化。

取 \(i=E,T_2,s\)，\(f_i\) 为上述去真空均值并归一后的向量，\(p_i\) 为目标投影范数平方。沿 [CROSS](CROSS.md) 的尺度，充分大 \(\beta\) 时三个 \(p_i\) 均大于 .27。前两个用 [LARGE (L5)](../small-numeric73/LARGE.md)，第三个用 (S1)。三种向量都严格中心中性，立方等型对不同的慢簇给精确禁戒。由第 72 轮在 \(6.4\) 以下的全色单态计数及 [第 71 轮谱收敛](../spatial-well71/SPECTRUM.md)，下一条可能有贡献的谱与目标相隔至少 \(.02\kappa\)，因为
\[
 2^{2/3}(6.4-6.38635831)>.02,\qquad 2^{2/3}(e_s-e_T)>.5 .
\]
这里用的是原一步负对数，并保留了完整真簇。设 \(T_\beta\) 为真转移，定义
\[
 C_i(n)=\langle f_i,(T_\beta/\lambda_0)^n f_i\rangle,\qquad
 R_i^{\rm time}(n)=\log\frac{C_i(n)}{C_i(n+1)}.
\]
由非负谱，
\[
 0\le C_i(n)e^{n\delta_i}-p_i\le(1-p_i)e^{-.02 n\kappa},\qquad
 0\le R_i^{\rm time}(n)-\delta_i\le\frac{1-p_i}{p_i}e^{-.02 n\kappa}.
\]
第二式也可直接用第一式和剩余正指数和单调递减得到。取 \(n=\lceil300\kappa^{-1}\log\beta\rceil\)，三份真隙误差均为 \(O(\beta^{-6})\)。以这些读数代入 (C7) 和 (C8)，在 \(L=\beta^{o(1)}\) 仍只多 \(O(L\beta^{-14/3})\)，因为各真隙与 \(\alpha/L\) 同阶。对不同裸参数需使用各自的 \(\kappa,n\)。理论上单个立方分量和次标量的 (C7) 仅需四个裸参数上各两种源、两个时距，共十六份真空相关。归一因子可在时距比中消去，标量真空均值仍须扣除。这里不给有限样本估计或固定物理长度细化的误差保证。
