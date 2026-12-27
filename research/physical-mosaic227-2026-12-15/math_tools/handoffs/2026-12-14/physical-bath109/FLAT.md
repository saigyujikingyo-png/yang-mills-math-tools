# 热秩发散时，真圆上的近零读数

本页在 [奇读数 (B8)](ODD.md) 的同一有界费用条件下，处理 \(X_j\to\infty\) 的任一子列。结论不预设首指数 \(b_j\to0\)，也不需要奇动量下端。前两节为有限格。

## 1　范数恒为一的片读数

使用 [#108 TRACE (17)](../physical-holonomy108/TRACE.md) 的 \(L^2(\pi)\)，其中 \(d\pi(x)=T^l(x,x)\,dx/K(l)\)。\(T\) 仍以普通首根归一，记其在 \(L^2(\pi)\) 上的酉搬运为 \(T_\pi\)。令
\[
 A=T_\pi^{l/2}/\sqrt{K(l)},\qquad k=A(x,y),\qquad
 L(x,y)=A^2(x,y)=\langle k(x,\cdot),k(y,\cdot)\rangle_\pi .
\]
\(A^2\) 表示算子平方，\(C(x,y)=k(x,y)^2\) 才是两片的联合密度，基准是 \(\pi^2\)。故每行 \(\xi_x=k(x,\cdot)\) 有范数一，且 \(0\le L\le1\)。定义
\[
 e=\iint C(x,y)(1-L(x,y))\,d\pi^2,\qquad
 \kappa={K(l)\over K(2l)},\qquad X=\kappa K(l),\qquad
 y_i=\kappa\nu_i^l .
\]
\(\nu_i\) 是全普通转移的本征值。于是
\(\sum y_i=\sum y_i^2=X,\ Q=\sum y_i(1-y_i)^2,\ \iint L^2=1/X\)。
所有 \(L^2\) 核范数均用 \(\pi^2\)。

取 \(s>0,\ sl\) 为整数。\(P=\kappa^s T_\pi^{sl}\) 逐点非负，算子范数为 \(\kappa^s\)。则
\[
 \boxed{\quad e\le
  2\left(\kappa^s-X^{-1}\sum_i y_i^{1+s}\right)
   +{3\over X}\left(Q+\sum_i(\sqrt{y_i}-y_i^s)^2\right).\quad}     \tag{B13}
\]
写 \(D=P(x,y)/\sqrt X,\ V=\sqrt X L(x,y)\)。有
\[
 \begin{split}
 k^2&=DV+k[(k-D)+(k-V)]-(k-D)(k-V),\\
 \|k-D\|_2^2&=X^{-1}\sum_i(\sqrt{y_i}-y_i^s)^2,\qquad
 \|k-V\|_2^2=X^{-1}\sum_i(\sqrt{y_i}-y_i)^2\le Q/X .
 \end{split}
\]
第一项乘 \(1-L\) 积分，因 \(0\le L\le1,\ P(x,y)\ge0\)，至多为
\(\langle1,P1\rangle-\operatorname{Tr}(PA^2)\le\kappa^s-X^{-1}\sum y_i^{1+s}\)。
设后两平方范数之和为 \(D_0\)，其余各项用 Cauchy，至多为
\(\sqrt{2 e D_0}+D_0/2\le e/2+3D_0/2\)。即得 (B13)。没有假定原概率下 \(P\) 是 Markov 核。

## 2　只用取值为正负一的片函数

令 \(Z(x)\) 为等距高斯过程作用在 \(\xi_x\) 上的实高斯，协方差 \(L(x,y)\)。从一组可数正交基和独立标准实高斯的级数在乘积 \(L^2\) 中定义即可。取 \(f(x)=\operatorname{sign}Z(x)\)，对几乎所有辅助抽样有 \(|f|=1\) 于 \(\pi\) 几乎处处。可以从点规变不变的基构造，因所有 \(\xi_x\) 都在 Gauss 空间且对 \(x\) 的点规变不变。将 \(f\) 在原圆两对径片的读数记为 \(F,G\)。用 \({\bf E}\) 表示仅对辅助高斯平均。

其二矩核为
\[
 R(x,y)={\bf E}f(x)f(y)=\tfrac2\pi\arcsin L(x,y),\qquad
 0\le R\le L,\qquad 1-R\le\sqrt{1-L}.
\]
最后一式在 \(\theta=\arccos L\in[0,\pi/2]\) 上用
\(\sqrt2\sin(\theta/2)\ge2\theta/\pi\)。得到
\[
 {\bf E}(1-\langle G,F\rangle)\le\sqrt e,\qquad
 \|R\|_{\rm HS}^2\le1/X .                                          \tag{B14}
\]
将 \(R\) 由单片等距嵌入搬到整圆，变成 \(F\) 的二矩算子，Hilbert–Schmidt 范数未变。因此对整圆内任意维数 \(r\) 的固定子空间 \(W\)，
\({\bf E}\|\Pi_W F\|^2\le\sqrt{r/X}\)。这里可以随格、随 \(H\) 选 \(W\)，在辅助抽样前选定。

令 \(P_\delta=\mathbf1_{[0,\delta/m^2]}(H)\)，\(b,m\) 见 [重叠块 (B1)](CHAIN.md)，\(W\subset\operatorname{ran}P_\delta\)。以 (B5) 积分可得
\[
 \boxed{\qquad
 \sup_{|f|=1,\ f\ {\rm 实、Gauss、单片}}
       \|(P_\delta-\Pi_W)F\|^2
       \ge 1-\sqrt{r/X}-C(1+b/\delta)\sqrt e .
 \qquad}                                                           \tag{B15}
\]
若只需秩，可直接用向量 \(F=\xi_{X_0}\)，\(G=\xi_{X_{l/2}}\)，二矩算子为 \(A^2\)，把误差的 \(\sqrt e\) 改为 \(e\)。于是
\[
 \operatorname{rank}P_\delta
       \ge X\,[1-C(1+b/\delta)e]_+^2 .                             \tag{B16}
\]
无穷秩时 (B16) 自动成立，(B15) 仍有内容。若去掉一份常根，右边的维数预算加一即可。未删去其余中心扇区。各 \(f\) 只在同一圆的一片读取，构造它们的核可依赖该物理形状。

## 3　为什么有界费用足够使误差消失

以下先按原提取取限。对固定 \(s\in(0,1/2]\)，可在原格用 \(\lfloor sl\rfloor/l\) 或同步对齐，热迹在固定正时长的取限用单调夹逼。只对 (B13) 的**右边**取热表极限。左边 \(e\) 不必先验收敛。设 \(\overline e_j\) 是其按原限序的上极限。

沿 \(X_j\to\infty\) 子列，由 (B8) 有
\[
 \kappa_j=e^{b_j/2}(1+O(1/X_j)),\qquad
 \sum_i y_i^p=\kappa_j^p K_j(p)=X_j+O_p(1)\qquad(p>0).
\]
其中 \(K_j(p)\) 的物理时长为 \(p u_j/2\)。在 (B13) 展开平方，三个幂次分别为 \(1,1/2+s,2s\)。固定 \(s\) 先送 \(X_j\) 至无穷，得
\(\limsup_j\overline e_j\le2(e^{s\sup b_j/2}-1)\)，再送 \(s\downarrow0\)，得 \(\overline e_j\to0\)。如果只用一个固定 \(s\)，该论证对正的 \(b_j\) 一般留下常数误差。

还可记录一个速度。由 [#106 短时上端 (4)](../physical-hotrisk106/README.md)，在 \(2^{1-j}\le p\le1\) 上，\(K_j(p)e^{p b_j/2}-h_j=O(e^{C/p^3})\)，且 \(X_j=O(j+1)\)。这里该页的时间为 \(p/2\)。在每个已取限的层上取 \(s=A(\log X_j)^{-1/3}\)，固定 \(A\) 充分大，于是
\[
             \overline e_j
     \le C\left(b_j(\log X_j)^{-1/3}+X_j^{-1/2}\right).            \tag{B17}
\]
确实 \(2s\ge2^{1-j}\) 最终成立，三个幂的总余项至多 \(O(\sqrt{X_j})\)。常数由同一短时上端取。这里没有让辅助时长先随格距趋零。

## 4　低谱、幅度和几何

因此对有界 \(b\) 的任何 (B1) 表，存在 \(\delta_j\downarrow0\) 使 (B16) 在原限序下要求至少 \((1-o(1))X_j\) 根。更强地，对任意 \(r_j=o(X_j)\)，任何原格子空间 \(W\subset\operatorname{ran}P_{\delta_j}\) 且 \(\dim W\le r_j\)，(B15) 的上确界趋于一。即使只保留 \(r_j\le\theta X_j\)，固定 \(0<\theta<1\)，仍有 \(1-\sqrt\theta-o(1)\) 的下端。例如可沿该子列取 \(\delta_j=(\log X_j)^{-1/12}\) 再取非增上包。若只用 (B16)，允许 \(\delta_j=(\log X_j)^{-1/6}\)。原单边的相应截点为 \(o(a^2/u_j^2)\)，按先固定层再细化的含义理解。

在 (B14) 取常数投影并用 (B5)，还得到存在一列整圆实读数 \(h\)，满足
\[
       |h|\le1,\qquad \operatorname{Var}h=1-o(1),\qquad
                           m^2\langle h,Hh\rangle=o(1).           \tag{B18}
\]
具体取 \(h=A_0B^{m^2}F\)。其幅度有界且均值与 \(F\) 相同。两者的平方距离、能量乘 \(m^2\) 以及平方均值之和平均趋零，故可在每个格上确定地择一。这个结论排除了仅靠低概率场承载全部近零读数的解释。\(h\) 本身不必是本征函数。

## 5　有限矩阵反查

若只有一个正时间的逐点非负、正定转移，不给任意短正时间的保正核，则上面的推理不能照搬。取 \(N\) 个位置，每个带一位正负号。记 \(P\) 为保留位置、平均符号的投影，\(J\) 为总平均。令
\[
       R=P+\gamma J,\qquad \gamma>0 .
\]
\(R\) 非负，最大本征值 \(1+\gamma\)。归一后可取作有限正时间核。其小幂本身也非负，所以此例仅检查**固定辅助时长留下的误差**。用均匀片律，根核算子 \(A=R/\sqrt{\operatorname{Tr}R^2}\) 仍有每行平方积分一。\(X=N+O(1),\ Q=O(1)\)，且 \(e=O(1/N)\)，但对 (B13) 中任一固定 \(s>0\)，第一项趋于 \(2((1+\gamma)^{2s}-1)>0\)。这说明必须另作短时间极限，不能据这项的固定上端声称 \(e\to0\)。例如可在 \(I-P\) 上另加 \(N^{-2}\) 使矩阵严格正定，不影响这些极限。
