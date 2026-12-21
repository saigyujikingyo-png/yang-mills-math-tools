# 附录 FB　确定性层权的精确 Gram 矩阵与紧支障碍

沿用 [HF1](../wilson-filling-2026-12-21/Schur_Hessian.md)、[WS491](../wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md)。源满足 $dG_b$ 在 $j_e>b+1$ 为零。$h=df$，$T=\nabla h$，$R=\Pi\delta_\rho h=S_m-\Pi\sigma f$，$D=D_m=\|R\|^2>0$，$M=M_m=m^2 D/\beta$，$N=E\sum_e|h_e|^2$。本节只用 $\sigma\ge0$。需要渐近结论时设 $N/M\le K$，$b/m\to a\le1/8$。所有层号 $j_e$ 都折叠两臂，时间边取两端点较小层号。

## FB.1　有限格恒等式

令 $J=\{b+2,\ldots,m\}$。记 $p_i(e)=\mathbf1_{\{j_e\ge i\}}$，$\phi=\sum_{i\in J}x_i p_i$，$I_x=\sum_i x_i$。则 $\Pi\delta_\rho(\phi h)=I_x R$。设
$$
 \begin{aligned}
 A_i&=\frac{\beta}{D}\sum_{j_e=i,\,j_f=i-1} EH_{ef}(h_e,h_f),\\
 B_{ij}&=\frac{\sigma}{D}E\sum_{j_e\ge\max(i,j)} |h_e|^2,\\
 C_{ij}&=\frac1D E\sum_{j_e\ge\max(i,j),\,j_f<\min(i,j)}\|T_{ef}\|_{\rm HS}^2,\qquad
 G=\operatorname{diag}(A)-B.
 \end{aligned}\tag{FB1}
$$
定向和式无额外 $1/2$。以 $\mathbf1$ 表示 $J$ 上的全一列向量。极化给
$$
 \begin{aligned}
 G-\mathbf1\mathbf1^\top
 &= C+\operatorname{Gram}\left(
    (1-\Pi)\delta_\rho(p_i h)/\sqrt D\right),\\
 \mathscr S(x)&:=x^\top(G-\mathbf1\mathbf1^\top)x
  =D^{-1}\left(\|d(\phi h)\|^2+
   \|(1-\Pi)\delta_\rho(\phi h)\|^2\right).
 \end{aligned}\tag{FB2}
$$
因为相邻共面层号至多差一，极化后右边面型不同跳跃没有交叉项。外微分与完整 Hessian 转置对称性则给 $C=D^{-1}\operatorname{Gram}(d(p_i h))$。$\mathscr S$ 就是（507）所用确定性余量。尤其 $A_i\ge1$，而且
$$
 \sum_{i\in U} A_i\le C_0 m^2\sum_{j\in U\cup(U-1)}n_j,\qquad
 n_j=M^{-1} E\sum_{j_e=j}|h_e|^2,\qquad\sum_j n_j\le K .
 \tag{FB3}
$$
这由基本面 Hessian 块一致有界、邻接重数有界和 $2|u||v|\le |u|^2+|v|^2$。未将每个混合配对当成正数。

## FB.2　固定紧支测试不可能使余量趋零

对任意 $x$，取 $x^+_i=|x_i|$，$V_x=\sum_i|x_i|$。$B$ 逐元非负，所以
$$
 \mathscr S(x)\ge\mathscr S(x^+)+V_x^2-I_x^2 .
$$
若 $x$ 在集合 $U\subset J$ 为零，$U\ne\varnothing$，任取支撑于 $U$ 的非负单位和向量 $y$。由（FB2）的正性，
$$
 \mathscr S(x^+)\mathscr S(y)
 \ge \left(V_x+(x^+)^\top B y\right)^2\ge V_x^2 .
$$
取 $y_i=1/|U|$ 于 $U$，由（FB3）得
$$
 \boxed{\quad
 \mathscr S(x)\ \ge\ V_x^2-I_x^2+
  \frac{|U|^2}{C_0 K m^2}V_x^2 .
 \quad}\tag{FB4}
$$
取 $\Phi'=\psi\in C_c(a,1)$ 非零且 $\Phi(a)=0$，用 $x_i=\Phi(i/m)-\Phi((i-1)/m)$。$V_x\to\int|\psi|>0$，并有一段长度为 $c m$ 的未用空档。故 $\liminf\mathscr S(x)>0$。同样结论适用于只在真内区作一次线性上升的折线。（507）的下界仍然成立，但对这类测试，寻求 $\mathscr S=o(\log R/\beta)$ 的方案已被（FB4）排除。此阻碍在没有李括号时也存在。

## FB.3　全臂唯一最优权及刚性

$G$ 正定。事实上 $G\succeq\mathbf1\mathbf1^\top$ 且非对角元非正，故 $x^\top Gx\ge |x|^\top G|x|\ge V_x^2$。进一步 $G^{-1}$ 逐元非负，因为 $L=\operatorname{diag}(A)^{-1/2}B\operatorname{diag}(A)^{-1/2}$ 半正定且谱半径严格小于一，$(I-L)^{-1}=\sum_{n\ge0}L^n$。于是
$$
 \begin{aligned}
 Z&=\mathbf1^\top G^{-1}\mathbf1\in(0,1],\qquad
 w=G^{-1}\mathbf1/Z,\quad
 \mathscr S_*=\min_{I_x=1}\mathscr S(x)=Z^{-1}-1,\\
 A_iw_i&=Z^{-1}+\frac{\sigma M}D\sum_{k\ge i}n_k
      \sum_{j\in J,\ j\le k}w_j\ \ge1,\\
 \mathscr S(x)-\mathscr S_*&=(x-w)^\top G(x-w)
                    \ge\|x-w\|_1^2\qquad (I_x=1).
 \end{aligned}\tag{FB5}
$$
$Z\le1$ 来自第一行最小值的非负性。$w$ 每项为正，且 $A_iw_i$ 随 $i$ 不增。对任意非空 $U\subset J$，
$$
 \sum_{i\in U} w_i\ge\sum_{i\in U} A_i^{-1}
 \ge\frac{|U|^2}{C_0m^2\sum_{j\in U\cup(U-1)}n_j}.
 \tag{FB6}
$$
这些是逐格实际量。可直接解一次正定线性方程，或用（FB5）中 $A_iw_i$ 的相邻差作一维递推。不需建立全后验马尔可夫生成元的矩阵表示。

以（FB2）在 $w$ 上的值为例，若 $A_i\le C m$ 于某固定正长度内区，则 $w_i\ge1/(Cm)$ 在该区成立。两槽同在该内区时，$|\phi_e-\phi_f|\ge |j_e-j_f|/(Cm)$。在增长格假设下可直接用（492）的折叠时间版，得 $\mathscr S_*\ge c\log R/\beta$。仅有（FB3）时不能从总和断言整个内区的逐点上界。

另一个有用的全臂判据是把所有外微分代价保留。由（FB2）有 $G-C\succeq\mathbf1\mathbf1^\top$，其非对角元非正，与 $G$ 同证正定。令 $Z_{\rm div}=\mathbf1^\top(G-C)^{-1}\mathbf1$。该矩阵非对角元也非正，故
$$
 Z\le Z_{\rm div}\le1,\qquad
 Z_{\rm div}-Z
 =\mathbf1^\top G^{-1} C(G-C)^{-1}\mathbf1
 \ge Z^2 w^\top C w .
 \tag{FB7}
$$
最后一步用 $(G-C)^{-1}\succeq G^{-1}$ 及二阶预解恒等式。$Z_{\rm div}$ 只优化投影而丢弃外微分，不能当成新独立上界。
