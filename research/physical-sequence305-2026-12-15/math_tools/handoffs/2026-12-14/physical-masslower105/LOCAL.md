# 原作用的单顶点检验

采用 [CUBE](CUBE.md) 的实表、[同一裸位移尺度律](../../2026-12-13/physical-renorm91/SCALING.md) 和 [原相接口](../physical-roofaudit100/BRIDGE.md)。群及表示按同一十月 Wilson 历史固定，李代数单且非交换，\(c_G=11C_A/(24\pi^2)>0\)。不需要把任一热圆的真空向量作为输入。本页给出压强的真实局部作用上端，含一项需由动力学支付的平方残差。长期通过率未证。

## 1　两张片上的精确内积

固定 \(u_0>0\)。在同一原格上取空间 \((2n)^3\)、时间 \(tn\)，其中 \(n\) 为 4 的倍数、\(na\to u_0/2\)，\(a\) 是原格距。暂取有限组 \(t\ge1\) 有理数，所有时间按同一格对齐。设 \(V=(2n)^3\)。写 \(Z_t=\operatorname{Tr}T^{tn}\) 为原配分，\(T\) 是两端各分一半磁面、时间边 Haar 平均的普通转移。只在此节用未减体积项的有限格。令
\[
    x=\log(u/u_0),\qquad \beta=B_{N,p}-c_Gx,\qquad
    H_t=\frac{t\log Z_1-\log Z_t}{t-1}\quad(t>1).
\]
每个固定的紧 \(x\) 段在充分细的原格上有 \(\beta>0\)。\(H_2=\log X\)。

在时间 0 与 \(n/2\) 读出整个空间片，联合密度为 \(p_t(y,z)\)，底测度为两片上的概率 Haar。令 \(A(y,z)=\sqrt{p_1(y,z)}\)，正核给
\[
 A=T^{n/2}/\sqrt{Z_1},\qquad
 p_t(y,z)=\frac{T^{n/2}(y,z)T^{(t-1/2)n}(z,y)}{Z_t},\quad
 R_t=p_t/p_1-1.
\]
以下内积按 \(p_1\) 计算。两个 \(A\) 的核值相乘是逐点乘法，\(A^k\) 是算子幂。精确地
\[
   \langle R_t,R_v\rangle
       =\frac{Z_1 Z_{t+v-1}}{Z_t Z_v}-1,\qquad
   R_2=\frac{A^3}{A\operatorname{Tr}A^4}-1,\qquad
   \|R_2\|^2=D.                                                     \tag{8}
\]
确实，把 \(p_t p_v/p_1\) 中的两条短臂约掉，余下两核首尾相接即可。故 \(X,D,R_2\) 都可从**一只普通短圆**的对径律算，\(X=1/\operatorname{Tr}A^4\)。压缩两片会减小这个 \(\chi^2\) 距离，不能直接替代它。

对原格每个几何面 \(f\) 记 \(s_f=1-\Re\operatorname{Tr} U_f/\dim\rho\)，\(S=\sum_f s_f\)。选短臂中部 \(n/4\) 的一个顶点 \(z_0\)，取四根正向出边，
\[
 L=\frac14\sum_{e:\,z_0\to z_0+\hat\mu}\sum_{f\ni e}s_f,\qquad
 \Psi=c_G nV\{\mathbb E_1[L\mid y,z]-\mathbb E_1 L\}.
\]
每个几何面有四条边，故 \(\mathbb E_t S=tnV\mathbb E_t L\)。各条边的六个邻面均在短臂内部，取 \(n\ge12\)。给定 \(y,z\) 后，这条臂的条件律与 \(t\) 无关。于是
\[
 \boxed{\quad C_t:=\langle R_t,\Psi\rangle
  =c_G nV(\mathbb E_t L-\mathbb E_1 L)
  =-\frac{t-1}{t}\partial_x H_t .\quad}                             \tag{9}
\]
这里 \(n,V\) 及几何随 \(x\) 固定。最后一步用 \(\partial_x\log Z_t=c_G\mathbb E_t S\)。若改用首根归一迹，两份真空导数按 \(t\) 精确消失。正的 \(C_2\) 对应于沿物理长度放大时 \(X\) 下降。

令 \(\theta\) 是经过两张端片的时间反射，则还精确有
\[
  I=\|\Psi\|^2=(c_G nV)^2\operatorname{Cov}_1(L,\theta L).
                                                                    \tag{10}
\]
这是因为两臂条件独立且互为反射，因而无需读接触方差。\(L\) 可改成该时间整层的空间平均，此时 \(I\) 可更小而 (9) 不变。两片及短臂仍取真实 Wilson 律。

## 2　替换成同一个星形邻域内的力

给李代数取原颜色度量的实正交基 \(E_b\)，在忠实酉表示中记
\[
 Q=-\sum_b E_b^2,\qquad P_0=1_{\{0\}}(Q),\qquad
 Q^+=(Q|_{P_0^\perp})^{-1}\text{ 在 }P_0\text{ 上延零}.
\]
由于基底在全部 \(G\) 共轭下仍正交，三矩阵均与 \(G\) 交换。对每根出边取
\[
 S_e^\star=-\sum_{f\ni e}\frac{\Re\operatorname{Tr}(Q^+ U_f)}{\dim\rho},
 \quad
 J_e=\beta\langle\nabla_e S_e^\star,\nabla_e S\rangle+
                 \sum_{f\ni e}\frac{\Re\operatorname{Tr}(P_0 U_f)}{\dim\rho}.
\]
沿左乘速度求导。令 \(\Delta_e\) 为这些导数平方和。每张面中该边出现一次，逆边的二阶项同号。把 \(Q^+\) 通过所有边并用 \(Q Q^+=1-P_0\)，得
\(\Delta_e S_e^\star=\sum_{f\ni e}\Re\operatorname{Tr}((1-P_0) U_f)/\dim\rho\)。
在该边条件积分内作 Haar 分部，底密度正比于 \(e^{-\beta S}\)，所以
\(\mathbb E[\Delta_e S_e^\star\mid\text{其它边}]=
\beta\mathbb E[\langle\nabla_e S_e^\star,\nabla_e S\rangle\mid\text{其它边}]\)。
分支群上也成立，每个连通分支内分别分部即可。故可在 (9)、(10) 和 \(\Psi\) 的定义里**同时**换成
\[
                  L^\star=6-\tfrac14\sum_{e:\,z_0\to z_0+\hat\mu}J_e .
                                                                    \tag{11}
\]
具体地，\(L,L^\star\) 给定两端后的条件均值相同。没有声称单个场上两者相等。若 \(Q=C_\rho I\)，则
\[
 C_t=\frac{c_G\beta nV}{4 C_\rho}\sum_{e:\,z_0\to z_0+\hat\mu}
       \big(\mathbb E_1|\nabla_e S|^2-\mathbb E_t|\nabla_e S|^2\big).
                                                                    \tag{12}
\]
基本 \(SU(2)\) 中四元数单位球的 \(C_\rho=3\)。写六个相邻面的向量部均按该边正向起点搬回，\(|\nabla_e S|^2\) 即这六个向量部之和的长度平方。对有多种 Casimir 的表示不能把 (11) 的双线性型强换成单一平方。若有只看有限商的分量，\(P_0\) 项也不能删。

## 3　物理压强的平方上端

任取正连续函数 \(w(x)\)，先在一个固定区间 \(0\le x\le X_*\) 上用。所有量先用同一原裸格。定义
\[
     R=R_2,\qquad {\cal E}_w=\|R-\Psi/w\|^2 .
\]
将 (8)–(10) 代入展开，逐格逐点精确有
\[
   (\log X)' + wD+I/w=w{\cal E}_w,\qquad
   X'+wXD+XI/w=wX{\cal E}_w .                                    \tag{13}
\]
符号由 (9) 决定。物理极限中 \(X,D\) 仍写作同样的字母，\(b(x)=u^4P(\infty,u,u,u)\)，\(u=u_0e^x\)。对非负积分变量用 \(\underline{\lim}\) 记沿同一相容提取先细格再大盒的下极限。于是
\[
 \boxed{\begin{split}
 X(X_*)+\int_0^{X_*} w\big(e^{b/1764}-1\big)^2\,dx
       +\underline{\lim}\int_0^{X_*} XI/w\,dx
 &\le X(0)+\underline{\lim}\int_0^{X_*} wX{\cal E}_w\,dx .
 \end{split}}                                                       \tag{14}
\]
确实由尺度律在固定紧段上 \(X,D\) 联合收敛，因为 \(H_t\) 的体积项完全抵消。对 (13) 的第二式先积分，有限格中的 \(\int wXD\) 有极限，再在实表上使用 (1)。不交换作用导数与连续提取。只对 \(I\) 与 \({\cal E}_w\) 各自取非负积分的下极限，此处没有相减两个潜在的无穷值。区间可以随意平移，前提是先固定它再取原限序。右端是真实作用的检验，里面的平方误差尚未普遍估计。

## 4　允许部分抵消和增长的判据

固定 \(0\le\eta<1\)，\(p=1+6/\nu\)，其中 \(\nu\) 如 [CUBE (7)](CUBE.md)。允许在每个有限格上选用单点或空间平均的 (9)。置
\[
 {\cal A}(Y)=\underline{\lim}\int_0^Y w(x)
                       ({\cal E}_w(x)-\eta D(x))_+\,dx .
\]
则
\[
 \boxed{\qquad
     \int_0^\infty w(Y)e^{-p{\cal A}(Y)}\,dY=\infty
        \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .
 \qquad}                                                            \tag{15}
\]
特别可取 \(w\equiv1\)、\(\nu=1.797\)，只需
\({\cal A}(Y)\le(1797/7797)\log(2+Y)+O(1)\)。
若可在充分晚处使剩余平方至多固定比例 \(\eta D\)，还可取 \(w=1/(1+x)\) 甚至 \(w=1/[(2+x)\log(2+x)]\)。该说法指固定物理区间上相应正部积分的原限序，不由若干有限格点的抽样直接给出。

证明。写 \(H=\log X\)。由 (13) 第一式积分再取极限，
\[
       H(Y)+(1-\eta)\int_0^Y w D\le H(0)+{\cal A}(Y).
\]
反设无共同隙，按 (7) 定义
\(B(Y)=(1-\eta)c_\nu\int_0^Y w(x)e^{-pH(x)}dx\)。
有 \(H(Y)\le H(0)+{\cal A}(Y)-B(Y)\)，故几乎处处
\[
   -\big(e^{-pB(Y)}\big)'
       \ge p(1-\eta)c_\nu e^{-pH(0)}w(Y)e^{-p{\cal A}(Y)}.
\]
左边的累计量至多一，得矛盾。证明只用原物理表上每个固定的有限 \(Y\)，最后才放大 \(Y\)。没有以配置扩散代替物理转移。

## 5　何种方向仍需真输入

给定两端后的条件均值相当重要。用未经条件化的单个 \(L\) 来上控 \({\cal E}_w\)，会额外付出
\((c_G nV/w)^2\mathbb E\operatorname{Var}(L\mid y,z)\)。
用 (10) 的对径乘积恰好避免它。即使 \(I>0\)，也可能 \(C_t=0\)。取两态实正转移
\(T=S\operatorname{diag}(1,r)S^\top\)，其中 \(0<r<1\)，\(S\) 为归一二阶 Hadamard 矩阵，给它作小角度正交共轭。各矩阵元仍正，所有热熵不变，导数插入在能量基中却有非零非对角元。中部插入的两端条件均值范数为正，内积 (9) 对一切 \(t\) 均为零。该例检验同一正核上的推理方向，没有原 Wilson 面作用。另一方面无论 \(C_t\) 如何，过小的 \(w\) 也可能把平方代价放大。以下 [热端计算](PROJECTION.md) 单独估计能由所有实时间辨认的局部作用部分。
