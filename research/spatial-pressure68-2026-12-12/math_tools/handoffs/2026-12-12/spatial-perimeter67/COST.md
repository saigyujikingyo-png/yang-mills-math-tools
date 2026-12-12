# 单步损失的锐系数和三维电流

## 1　原圆

固定连通紧矩阵群 \(G\)，忠实酉表示 \(\rho\)，取
\(\Phi=\mathrm{ReTr}\,\rho/\dim\rho\)，环境与李代数均用对应的归一实 Frobenius 度量。四维各向同性普通 Wilson 概率的密度正比于
\(\exp[\beta\sum_p\Phi(U_p)]\)，每个几何面只计一次。各向格长至少 4。在所有渐近式中 \(\beta\to\infty\)，四个周期全趋于无穷。没有钉住中心扇区或指定拓扑扇区。

令 \(\pi\) 为任一固定不可约酉表示，取正交李基 \(e_a\)，写
\[
  -\sum_a d\pi(e_a)^2=\mathcal C_\pi I,\qquad
  \|M\|^2=\operatorname{Tr}(M^*M)/\dim\pi .
\]
群元的 \(\pi\) 矩阵均有范数 1。只需考虑非平凡 \(\pi\)。这里允许 \(\pi\) 不在 \(\rho\) 中。紧性、忠实性和局部光滑性给
\(\|\pi(U)-I\|\le C_\pi'\|\rho(U)-I\|\)。故[上轮矩形矩界](../spatial-maxwell66/PERIMETER.md)适用于每个固定 \(\pi\)。[上轮开路矩界](../spatial-maxwell66/SECTORS.md)中将端点表示改为 \(\pi\) 也成立，所需的环境延拓见下。

在一张空间片上取有共同首尾点的带权路径平均
\(M(X)=\sum_\gamma p_\gamma\pi(X_\gamma)\)，\(p_\gamma\ge0,\sum p_\gamma=1\)。
每条路径内无向边不重复。两片间用该时间轴的真实时间键对齐。记
\[
 Q_M(j)= E\operatorname{Re}\langle M(X_0), M(X_j)\rangle .
\]
此处对齐已包括两根端点时间路。截面乘法算子写为 \(M_{ab}\)，保留截面磁半权的未投影转移为 \(B\)，Gauss 投影为 \(P\)。积分后
\[
 Q_M(j)=\frac{\sum_{a,b}\operatorname{Tr}(M_{ab}^* B^j M_{ab}P B^{T-j})}
  {\dim\pi\,\operatorname{Tr}(PB^T)},\quad 0\le j<T .                 \tag{1}
\]
分子在 \(B,P\) 的共同本征基中是非负指数矩，零本征值按整数幂解释。开弧不能每格都重投 \(P\)。特别在 \(Q_M(0)>0,\ Q_M(1)>0\) 时，
\[
 Q_M(j)\ \ge\ Q_M(0)
       \left(1-\frac{E\|M(X_0)-M(X_1)\|^2}{2Q_M(0)}\right)^j .
                                                                    \tag{2}
\]
这个不等式只比较同一个真实圆上的整数时距。

## 2　一份环境噪声

设 \(g\) 是有界矩阵值函数，\(\xi\) 是全片各边环境独立标准实 Gaussian 向量，
\(\bar g(X)=E_\xi g(X+\xi/\sqrt\beta)\)。沿一格真实时间键对齐至 \(X,Y\) 后，若 \(\bar g=M\)，则
\[
 \boxed{\quad
       E\|M(X)-M(Y)\|^2
             \le E\operatorname{Var}_\xi g(X+\xi/\sqrt\beta).
                 \quad}                                            \tag{3}
\]
方差取归一 Frobenius 均方差。为证此式，写电核
\(K(X,Y)=e^{\beta X\cdot Y}=\int v_X(z)v_Y(z)d\gamma(z)\)，
\(v_X(z)=\exp(\sqrt\beta X\cdot z-\beta |X|^2/2)\)，\(\gamma\) 为标准实 Gaussian 概率。两端半磁权另外保留。给两端后 \(z/\sqrt\beta=X+Y+\xi/\sqrt\beta\)。取
\(H_X(z)=M(X)-g(z/\sqrt\beta-X)\)。
将含 \(H_X,H_Y\) 的 Gram 核与剩余正算子 \(PB^{T-1}\) 收缩，迹非负。改写回原积分即
\[
  0\le -E\|M(X)-M(Y)\|^2+
      E\operatorname{Re}\langle g(Y+\xi/\sqrt\beta)-M(Y),
                                g(X+\xi/\sqrt\beta)-M(X)\rangle .
\]
最后用 Cauchy 和两个边缘相同。这个证明不在带电观测的中部插入 Gauss 投影，不需要估计全部未投影热迹。

令 \(\mathcal P\) 为管状邻域内的最近点投影。乘以光滑的距离截断，该截断在群上恒为 1、支撑在管内、值域在 \([0,1]\)，得到光滑有界的
\(R(z)=(\text{截断})\,\pi(\mathcal P z)\)，管外延为零。保持左右等变与伴随等变。于是
\[
 E_\xi R(X+\xi/\sqrt\beta)=\alpha_\beta\pi(X),\qquad
              1-C/\beta\le\alpha_\beta\le1 .
\]
第一式由 Schur 和反演，第二式由群上紧性和二阶 Taylor。最近点投影在群上的导数是切向正交投影。路径中每根正边使用 \(\alpha_\beta^{-1}R\)，逆边取伴随，按 \(p_\gamma\) 求和得到 \(g\)。逐路独立给 \(\bar g=M\)。当长度至多 \(A\beta\) 时乘子积有统一上端，每一环境坐标的偏导数按边分组有
\[
      \|\partial_e g\|\le C_{G,\pi,A}\,a_e,\qquad
      a_e=\sum_{\gamma\ni e}p_\gamma .                              \tag{4}
\]
这里及以下，单边导数范数包括环境正交基方向求和。

## 3　固定端点与任意固定连接路

记 \(\mathscr G(x)=(-\Delta_{\mathbb Z^3})^{-1}(0,x)\)，其中
\[
 \mathscr G(x)=\int_{[-\pi,\pi]^3}
   \frac{e^{ip\cdot x}}{2\sum_{j=1}^3(1-\cos p_j)}\,\frac{d^3p}{(2\pi)^3}.
\]
单位电阻按每根无向边只计一次。取任一固定空间路 \(S\) 从 \(0\) 到 \(x\)，允许固定次数回退。若 \(u\to\infty,\ u\le A\beta,\ u<T\)，则
\[
  Q_S(u)\ \ge\
   \exp\{-\mathcal C_\pi(\mathscr G(0)-\mathscr G(x))u/\beta\}
                   -o(u/\beta).                                   \tag{5}
\]
这里 \(S\) 在公式中代表 \(\pi(X_S)\)。对任意固定的有限多个 \(x,S\) 可同时使用。

先在一个固定的三维盒中作单位流，从 0 到 \(x\)。取最小能量流，依电势下降分解为不重复的路，取该分解的概率平均 \(M\)。任意固定盒内的定规坐标在 \(L^2\) 中距平坦为 \(O(\beta^{-1/2})\)，因为每个基本面有此界，定规树上的每条基本圈能拆为有限个共轭面。故
\(E\|M-S\|^2=O(\beta^{-1})\)，
\(1-Q_M(0)=O(\beta^{-1})\)，后式由两独立抽路的差平方得到。
在平坦场处对 \(g\) 求导，只有切向保留，沿边 \(e\) 的系数恰为带符号的单位流 \(j_e\)。于是
\[
 \beta E\operatorname{Var}_\xi g(X+\xi/\sqrt\beta)
               \longrightarrow \mathcal C_\pi\sum_e j_e^2.          \tag{6}
\]
该极限先固定盒求，由光滑 Taylor、Gaussian 二阶矩、有限条路和规范等变即得。由 (2)–(3)，得到 (5) 中以 \(\sum j_e^2/2\) 代替格林函数差的下端。换回 \(S\) 时先比较
\(\big(E\|M(X_0)-M(X_u)\|^2\big)^{1/2}\)，误差 \(O(\beta^{-1/2})\)。
其平方的误差为 \(O((1+\sqrt u)/\beta)=o(u/\beta)\)，即使 \(u/\beta\to0\) 也成立。盒增大时最小能量趋于 \(2(\mathscr G(0)-\mathscr G(x))\)，见 [FLOW](FLOW.md)。在 \(\mathbb Z^3\) 上 \(\mathscr G(x)\ge0\)，因此 (5) 也给统一系数 \(\mathcal C_\pi\mathscr G(0)\)。若 \(x=0\) 取恒等路即可。
