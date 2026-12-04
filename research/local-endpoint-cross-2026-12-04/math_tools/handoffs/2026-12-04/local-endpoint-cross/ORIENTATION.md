# 完整旧层方向位的有符号费用

在有限空间的时间真空令 \(B\) 为中央有向旧层，\(B^+\) 只保留该层与横轴交换像的无序对。相同几何下 \(f,g\) 都是奇词，所以 \(\Pi_{B^+}f=\Pi_{B^+}g=0\)。逐起点的局域试词使用过其切口原点的横轴交换。远端为 \(E_\ell=(X_{-\ell},X_\ell)\)。第 45 轮的方向位费用与其旧层极限为

\[
D_\ell=\langle(\Pi_{B,E_\ell}-\Pi_{B^+,E_\ell})f,g\rangle
=\mathbb E[p(1-p)\delta_f\delta_g],\qquad
D_\infty=\langle\Pi_B f,\Pi_Bg\rangle .
\]

写 \(T_C=\Pi_{C,E_\ell}-\Pi_C\)，则精确有
\[
D_\ell-D_\infty=\langle T_Bf,T_Bg\rangle-\langle T_{B^+}f,T_{B^+}g\rangle .
\]
对中心片的任意子信息 \(C\)，令 \(\pi_c\) 为中央给定 \(C\) 的真条件律，\(u=\sqrt{k_\ell(x,y)k_\ell(y,z)}\)，\(h=\int u^2d\pi_c\)。相对参考端片律 \(d\pi(x)d\pi(z)\) 的真实端点密度为 \(h\)。若 \(|v|\le V\)，用 \((u-\sqrt h)(u+\sqrt h)\) 表示后验与先验的差，且 \(\int(u+\sqrt h)^2d\pi_c\le4h\)，得
\[
h|\mathbb E[v\mid c,x,z]-\mathbb E[v\mid c]|^2
\le4V^2\int(u-\sqrt h)^2d\pi_c
\le8V^2\int(u-1)^2d\pi_c .
\]
末步用 \(\mathbb E_c u\le\sqrt h\) 与均方配方。积分掉 \(c,x,z\)，有 \(\mathbb E(u-1)^2\le2S_{2\ell}\)。确切地说，给 \(y\) 后记 \(a(y)=\int\sqrt{k_\ell(x,y)}d\pi(x)\le1\)，则该期望为 \(2\mathbb E_y[1-a(y)^2]\le4\mathbb E_y[1-a(y)]\le2\|k_\ell-1\|_2^2\)。因此
\[
|D_\ell-D_\infty|\le32\|f\|_\infty\|g\|_\infty S_{2\ell},\qquad S_j=\operatorname{Tr}P^j-1 .
\tag{5}
\]
四格原一格时步绕圈在 \(\ell=96\) 的预算小于 \(6.55784\,10^{-6}\)。若旧层费用本身的上端不超过 \(1.344216\,10^{-5}\)，即可过历史门槛 \(2\,10^{-5}\)。六格用本盒 \(S_6\) 单列计算。八格保留原热圆，式 (5) 的真空预算缺该盒数据。[主控方向位与历史门槛](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e6787818c11e3718eb6a129cdd1afcfc92b86779/research/endpoint-sewing-2026-12-04/math_tools/handoffs/2026-12-04/endpoint-sewing/ORIENTATION.md)

### 真实旧层的可测包围

用原路径中 \(\ell_0=(L_++L_-)/2\) 和 \(g(Y)\) 作一个二维向量 \(v\)。条件期望塔给 \(\Pi_B\ell_0=\Pi_B f\)，热圆以保留对径片的 \(f_N\) 有同样等式。在每一母场上独立启动两趟扫描，固定真正有向旧层 \(B\) 和两张时间片 \(X_{\pm4h}\)，其余活动链接都重抽。设 \(Z_0\) 是给定母场的扫描平均，则 \(\Pi_BZ_0=\Pi_B v\)。用两个独立分支读 \(U=\mathbb E Z_0Z_0^*\) 的三项，含有符号交叉。对预定的旧层可测 \(H\)，
\[
J=\frac{\mathbb E[vH]\mathbb E[vH]^*}{\mathbb E H^2}\ \preceq\
X=\mathbb E[(\Pi_Bv)(\Pi_Bv)^*]\ \preceq U.
\]
当 \(H\) 成本下端为零时可取 \(J=0\)。令 \(M=U-J\)，则 \(-M/2\preceq X-(U+J)/2\preceq M/2\)。正支撑上化成自伴收缩得到
\[
\left|D_\infty-(U_{12}+J_{12})/2\right|\le\tfrac12\sqrt{(U_{11}-J_{11})(U_{22}-J_{22})}.
\tag{6}
\]
共核上全部相关行消失，所以奇异 Gram 也可用。另对 \(X-J\succeq0\) 及 \(X_{11}\le A\) 作有符号包围。有限热圆可读的旧层交叉以该圆 \(f_N\) 定义。第 45 轮半宽 96 的比较用真空转换后的输入。

一个公平取向位 \(b=\pm1\)，另有独立公平隐藏位。在两种隐藏值上分别取 \(f=b(3,-1),\ g=b(-1,3)\)。真实方向位费用为 1，原同臂的 \(\mathbb E[fg]=-3\)。该例保留奇性，明确显示同一次读数可将费用的符号读反。[精确检验](audit.py)
