# 第 60 轮横向四点条件费用审计

据 2026 年 12 月 12 日工作稿 dual-innovation60/CROSS.md 校核。本文单独列出假设及归一。在原四维周期 \(R\) 的 Wilson 圆上，\(4\mid R/a\)，原时间传递按最大本征值归一为 \(T\)。固定 \(R\)，先假设 \(S=\log\operatorname{Tr}T^{R/(4a)}\le S_R<\infty\)，再取充分细的格。两真实端片记 \(\mathcal E\)。近端两侧分别取 \(|P_i|,|U_i|\le1\)，给定端片后两臂独立，记 \(W_i=P_iU_i\)，支架半宽 \(\le b\)。空间锚取格点，每个半径 \(r\ge1\) 的盒内至多 \(C_0 r^3\) 个。记 \(C^+=\operatorname{Cov}(U\mid\mathcal E),\,Q^-=E[PP^\top\mid\mathcal E]\)。

## 原式 (1)

旧域 \(\mathcal A_-\) 含完整旧弧和两片。于是
\[
 E\operatorname{Cov}(W\mid\mathcal A_-)=E[C^+\circ Q^-]\preceq E DD^\top ,
 \qquad D=(1-\tau_{-H e_t})^kW .
\]
等号由逐项 \(P_iP_j C^+_{ij}\) 对旧域再平均。右侧只需 \(D-W\) 的所有平移项都在旧域可读，此时两侧条件协方差相同。要求 \(H>4b+2,\ kH+2b<R/8\)，旧弧及补弧远端余量照原稿。取全一方向得到 \(E\operatorname{tr}(C^+Q^-)\)。此处右侧的时间差是对**整个乘积**作的，单独平移 \(U\) 后不能直接以相同的距离估计。

## 原式 (7) 和整数余步

固定两格点锚沿 \(x\) 的最大环距 \(d\le R/2\)，偶数 \(p\ge2\)，令 \(L=R/p,\ 1024(b+kH)\le L\le d\)。将宽 \(l_0=2a\lfloor L/(16a)\rfloor\) 的真带核 \(C_i\) 包入
\(B_i=T^{(L-l_0)/(2a)} C_i T^{(L-l_0)/(2a)}\)。
沿 \(x\) 的闭迹 Hölder 权为
\[
       1/p,\quad(d-L)/R,\quad 1/p,\quad(R-d-L)/R.
\]
和为一，空段恰给 \(Z(R)^{1-2/p}\)。若一段长度为零，取算子范数一。故
\[
 |E D_iD_j|\le\prod_{s=i,j}
        [\operatorname{Tr}(B_s B_s^*)^{p/2}/Z(R)]^{1/p}.
\]
对非格点锚应以实际格点中心重算 \(d\)，或预留 \(L\le d-2a\)。取中心 \(n_j=\lfloor jR/(pa)\rfloor\)，含 \(n_p=R/a\)，则 \(\sum(n_{j+1}-n_j)=R/a\)，每段与 \(L\) 差小于 \(a\)。带外任一长度改动都在 \(3L/4\) 以上，\(|e^{-E s}-e^{-E s'}|\le(8a/L)e^{-EL/2}\)。按其余间隙同给长度 \(L/2\) 及每带 \(\|C_i\|\le2^k\)，逐项望远镜得相对原方圆配分的**绝对**误差
\((8pa/L)2^{kp}e^S\)。只在先固定 \(R,p,k\) 时取小于 \(R^{-5p}\)。无索引整除假设。实际一组中心交替复制后，弧长不同的迹未必非负，故先取模再加余项。

## 原式 (6) 的斜环

反射副本 \(p\) 份，把每个真实时间差写为
\(I-\tau_{H e_x}+\tau_{H e_x}(I-\tau_{-H(e_x+e_t)})\)。
选多数方向，保留 \(r\ge kp/2\) 个差，其他展开，至多 \(4^{kp}\) 个平移积。换斜轴 \(u=x+t\) 时，法向步长为 \(2a\)，差分跨 \(2H\)。闭合保留半周期切向酉平移。用 \(l=2a\lfloor L/(8a)\rfloor\) 的带，实法向间隙在半径 \(L/16\) 的复圆盘内仍为正。插入的 Schatten 权各为 \(1/(4p)\)，各段实部按 \(3g'_j/[4(R-pl)]\) 摊分。\(F_*(r)\) 是所选轴**未归一**的无扭正幂对数迹，\(F_0=\log\mathcal Z_\square(R)\)。
置 \(\delta=1-4pl/R\)。短幂插值系数 \(1-2\delta,2\delta\)，长幂以 \(1+\delta/3\) 乘 \(F_*(R)\)。得
\[
 \begin{split}
 &\tfrac14 F_*(4pl)+\tfrac34 F_*(4(R-pl)/3)-F_0\\
 &\ \le (1-\delta/4)(F_*(R)-F_0)
             +(\delta/2)(F_*(R/2)-F_0/2)\\
 &\ \le\Gamma+\delta S\le\Gamma+1.
 \end{split}
\]
其中 \(\Gamma=\log\mathcal Z_\diamond(R)-F_0\)。初稿首系数 \(1-\delta/2\) 少了 \(\delta(F_*(R)-F_0)/4\)，工作稿已修为 \(1-\delta/4\)。使用 [CHECK59](CHECK59.md) 的原体积比较后最终费用不变。

每带 Cauchy 多重导数付 \(r_j!(32H/L)^{r_j}\)。用 \(r_j\le k,\ 32kH/L<1\)，得 \(4^{kp}(32kH/L)^{kp/2}=(512kH/L)^{kp/2}\)。两次 \(p\) 次根，连同上述余步给
\[
       |E D_i D_j|\le2 e^{2(\Gamma+1)/p}(512 k H/L)^k+2R^{-10}.
\]
最大行和用的是 \(E DD^\top\) 的绝对值，上面的矩阵序不提供 \(E[C^+\circ Q^-]\) 的逐项绝对值比较。固定 \(k>3\) 时分壳求和给 \(O_k(1+M[(1+\Gamma)/R]^k)\)。若 \(\Gamma=o(R)\)，令 \(k=\lfloor\epsilon\log R/(4\log4)\rfloor\)，按原稿 \(B\ge512\exp(4+32\log4/\epsilon)\)，取 \(p=2\lfloor R/(2BkH)\rfloor\)。远对至多 \(R^{-7}\)，近对每行至多 \(O((BkH)^3 4^k)\)。总成本 \(O_\epsilon(MR^\epsilon)\)。这些结论均沿用固定物理盒的热迹上端，不给出该上端或 \(\Gamma=o(R)\) 的四维证明。

## 第 60 轮固定稿的加强

[正式包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12) 中的 CROSS (8a) 可用固定 \(H\)。滤子
\[
 D(T)=(1-T)^k\sum_{j=0}^{k-1}\binom{k+j-1}{j}T^j
\]
在原点到 \(k-1\) 阶等于常量一，其余支架只在 \(k,\dots,2k-1\)，系数绝对和至多 \(2^k\binom{2k-1}k\le8^k\)。只要把 \(kH\) 留给支架，\(\log R\) 宽度也可用。这里要缩小 \(k/\log R\) 的常数以支付 \(8^k\)。[geometry.py](geometry.py) 保留 64 次完整整数检查。

CROSSNOTE §7 取 \(p\) 为二次幂，真实余步不用任何热态上端。递推时 \(2m\) 份、当前间隙 \(g\)，取 \(g'\) 最近于 \(2g-g_0\)，\(g''=2g-g'\)。于是 \(g''\) 距原 \(g_0\) 至多半格，\(g'\) 至多一格半。令
\[
 A=K_{g''/2} C K_{g'/2},\qquad B=K_{g''/2} C^* K_{g'/2}.
\]
交替原迹为 \(\operatorname{Tr}(AB)^m\)，Schatten 上端用两项 \(\operatorname{Tr}(AA^*)^m,\operatorname{Tr}(BB^*)^m\) 的较大值。每项以实际整隙 \(g'\) 合并，留下 \(m\) 份真实整数插入及一个新间隙 \(g''\)。到一份时剩余间隙因总长固定也为整数。内层用 \(4p\) 重复同样操作，复幂只付真实插入之间的自由间隙，故普通轴总费一，斜向仍付 \(e^\Gamma\)。这个版本优于上面的初稿插值。[pressure.py](pressure.py) 另核二分余步与非交换矩阵。二分并没有取消斜环本身。

## 双向臂与热端

SHIFT (9)–(15a) 要使用 \(P,z_0,z_1,V\) 及相反的真实臂长。近端的残余是 \(f_1-E[f_1\mid z_0]\)，另一向为 \(E[p_0\mid z_1]-p_0\)。交乘权是两种三片密度逐点取小。不能先各自归一后相加。位移两端分别为 \(\sigma+c+a,\sigma+c\)，取 \(c=1\)。[shift.py](shift.py) 在非平凡正核、带朝向的插入与不等长半弧上枚举两向配对。SHIFT (12) 的 Hilbert–Schmidt 费用恰为
\(\|K_{R/8}\|_{\mathrm{HS}}/\sqrt{Z(R)}=\exp(H_R(R/4)/2)\)。
这只用于每个固定 \(R\) 上的细化余项。

PRESSURE (P3) 直接除三片条件密度。两边的 \(K_l,K_{R-l-b}\) 消去，余下
\[
 I(X_0;X_b\mid X_{-l})
  =h_b+S(R)-h_{l+b}-h_{R-l}\le h_b-S(R).
\]
再给夹在 \(b\) 与 \(-l\) 间的第四片，因两侧弧条件独立，费用只减。由 \(K_b^2/Z(2b)\) 的相对熵及 \(S\) 凸性，\(s\le R/3\) 时 \(h_s-S(R)\le(R-s)H_R(2s)/(R-2s)\)。沿两条臂分别求和并代 LABEL 与定向 Hellinger 余量得到 (P5)。取 \(s\) 为不小于 \(t/2\) 的格点且 \(s\ge1\)，上取整使 \(H_R(2s)\le H_R(t)\)。把低窗行 \(c e^{-gs}\) 平方后得到 \(e^{-gt}\) 的固定常数倍。由 (P6) 在 \(t\sim C\log R,\Gamma=o(R)\) 时，额外指数为 \(o(\log R)\)。比较同格上端 \(R^{\delta+o(1)}\) 得每个覆盖相的条件结论 \(\Delta\ge(3-\delta)/C\)。[PRESSURE](PRESSURE.md) 给这两项输入之一的进一步分解。这里没有重证上游的物理极限构造。
