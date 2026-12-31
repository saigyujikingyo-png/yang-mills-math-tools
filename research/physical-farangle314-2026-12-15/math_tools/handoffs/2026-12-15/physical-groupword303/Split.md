# 任意切点与趋一端的指数

采用 [T15](Minimal.md) 的二元临界保 Haar 情形。\(t=p-1\ge2\)，各段固定无向分组，\(U_j,b_j\) 为两个实际积，按参考类排列。记 \(r_j=q^{m_j}\)，\(\delta=\max_jr_j\)，\(S=\sum r_j^2\)，\(T=\sum r_j\)，\(\kappa=32/27\)，\(\omega=\min_{1\le k<t}r_kr_{k+1}\)。以下绝对常数适用于一切足够小的 \(\delta\)，不限制路数、\(\beta\) 及两和的大小。

## 可在任意相邻两段间切开

令 \(B_j=b_1\cdots b_j\)，\(C_j=b_{j+1}\cdots b_t\)，\(G_j=B_{j-1}U_j b_j^{-1}B_{j-1}^{-1}\)。取使 \(\omega\) 最小的切点 \(k\)。T15 读回 \((G_1,\ldots,G_t,B_t)\) 后，改用
\[
  W_j=G_j\quad(j\le k),\qquad
  W_j=B_t^{-1}G_jB_t=C_j^{-1}(b_j^{-1}U_j)C_j\quad(j>k).
\]
保留 \(B_t\)。改坐标对积 Haar 可逆且保 Haar。左、右两半各用独立原段，在实际条件律下相互独立。

由 G7 各对的密度为 \(1+O(r_j)\)。给定全部 \(W\)，\(B_k,C_k\) 仍独立，密度分别为 \(1+O(r_k),1+O(r_{k+1})\)。以左半为例，给定前 \(k-1\) 段，再给出 \(W_k\)，相当于给定 \(U_k b_k^{-1}\)。在 \((U_k b_k^{-1},b_k)\) 坐标下联合密度与边缘皆为 \(1+O(r_k)\)，取比后再经左乘 \(B_{k-1}\) 和条件平均即得。右半反序同理。故 \(B_t=B_k C_k\) 的条件密度是两个条件密度的卷积，常数与中心化项混卷都为零，余
\[
              dP(B_t\mid W)/dH=1+O(\omega).                    \tag{5}
\]
这一步在 \(\beta=0\) 仍成立。切点 \(k=t-1\) 即只改末段。

令 \(h_j\) 为左半 \(U_jb_j^{-1}\)、右半 \(b_j^{-1}U_j\) 的无条件段相对元密度，此处始终已给精细背景。以 \(\prod h_j\) 对积 Haar 的二元试验为输入，可以生成 \(W\) 的实际律与 Haar 基准。给每个相对元，用实际条件核抽取其 \(b_j\)，然后左半正序、右半反序共轭。实际输入给正确联合律，Haar 输入时每一步新元在此前所有变量给定后仍是 Haar，故输出为积 Haar。这里只比较两个测度，无需原场重抽。因而 TV 与密度峰值有数据处理上界。全单位时相对元共轭不变，\(W\) 自身恰有积律 \(\prod h_j\)。

## 有限和与趋一端

一段的相对元密度写为
\[
 h_j(x)=1+4\langle v_j,x\rangle+e_j(x),\quad
 |v_j|\le r_j,\quad \|e_j\|_\infty\le C r_j^\kappa .
\]
基本系数是 \(E[U_jb_j^{-1}]\) 或 \(E[b_j^{-1}U_j]\)，后一项可由转置后再取四元数共轭得到。全单位时两者皆 \(r_j\cdot 1\)。由 [Pair (4)](Pair.md) 或 G5 的同标号界，余项与常数、线性项正交。因此 \(D_j=h_j-1\) 在 Haar 下方差是 \(4|v_j|^2+O(r_j^{2\kappa})\)。

记 \(V_*\) 为精细背景 TV 上确界，\(L_*\) 为密度减一的一致范上确界。以 \(X_j\) 表独立 Haar 实部。由 (5) 及上述数据处理，
\[
 \left|V_*-\tfrac12 E\left|\prod_j(1+4r_jX_j)-1\right|\right|
 \le C\left(\omega+\sqrt{\sum_j r_j^{2\kappa}}\right).          \tag{6}
\]
确实对每个因子去尾的 Hellinger 平方代价为 \(O(r_j^{2\kappa})\)，积律下可加。余下的一维幅度可由对称性及凸性逐个增到 \(r_j\)，全单位取到。\(S\to0\) 时常数项与线性项之外的积展开在 \(L^2\) 下平方为 \(\prod(1+4r_j^2)-1-4S=O(S^2)\)，所以 \(V_*=2E|\sum r_j X_j|+O(S+\sqrt{\sum r_j^{2\kappa}})\)。\(S\to\lambda\in(0,\infty)\) 时对数似然在 Haar 下收敛到 \(N(-2\lambda,4\lambda)\)，用有界函数 \((1-\exp x)_+\) 得 \(V_*\to2\Phi(\sqrt\lambda)-1\)。

\(S\to\infty\) 时可加强为
\[
 -\log(1-V_*)=S/2+O\left(\sqrt S+\sum_j r_j^{2\kappa}+\omega\right).   \tag{7}
\]
证明取 \(A_j=E_H\sqrt{h_j}\)，带权概率 \(dQ_j=\sqrt{h_j}\,dH/A_j\)。
由 \(\|D_j\|_\infty\le C r_j\) 一致展开，
\[
 \log A_j=-|v_j|^2/2+O(r_j^{2\kappa}),\quad
 E_{Q_j}\log h_j=O(r_j^3),\quad
 E_{Q_j}(\log h_j)^2=O(r_j^2).
\]
第二式用 \(\sqrt{1+x}\log(1+x)=x+O(x^3)\)。积律重叠为
\[
 E_H\min(1,\prod h_j)
 =\prod A_j\; E_{\prod Q_j}\exp(-|\sum_j\log h_j|/2).
\]
最后期望至多一，由 Jensen 至少为 \(\exp[-C(\sqrt S+\sum r_j^3)]\)。重叠经上述生成 \(W\) 的核只能增加，再给出 \(B_t\) 至多损失乘因子 \(1-C\omega\)，由 (5) 即见。全单位只看 \(W\) 给相反方向。因 \(2\kappa<3\)，合并得 (7)。

同理不限制 \(T\) 即有
\[
        \log(1+L_*)=4T+O\left(\sum_j r_j^\kappa+\omega\right).    \tag{8}
\]
上界用每段 \(1+4r_j+Cr_j^\kappa\) 及 (5)，下端偏差用 \(1-4r_j-Cr_j^\kappa\) 与 \(1-C\omega\) 相乘。因 \(\prod(1+x_j)+\prod(1-x_j)\ge2\) 对非负 \(x_j\le1\) 成立，负偏差也由同一个正峰上界控制。全单位 \(W\) 边缘在全一处即有 \(\prod(1+4r_j+O(r_j^\kappa))\)。这也给出 \(T\to0\) 的相对误差结论与 \(T\to\infty\) 的对数增长率。

在本目录运行 `python3 -IB split.py`，用八元四元数群的三段有理模型枚举两个切点、任意给定方向和共轭不变两类权，检查反向坐标、条件卷积界、TV 收缩及共轭不变时的积边缘。这项有限检查只验证坐标与条件化的代数部分。三球频率估计另见 [Pair](Pair.md)。
