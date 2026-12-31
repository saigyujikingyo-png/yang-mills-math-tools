# 两个正的余项密度与闭合的原作用方程

沿用 [TRIANGLE](TRIANGLE.md) 的时间单位 \(u/2\)、空间 \(u^3\) 和原限序。这里 \(C_2\) 也只用时间至 \(u\)，无需 \(Z_3\)。写
\[
       X=Z_1^2/Z_2,\quad Q=Z_{3/2}^2/(Z_1 Z_2),\quad
       \delta=1-Q,\quad C_t=c_G nV(\mathbb E_t L-\mathbb E_1 L).
\]
本页将两条尺度导数都写成同一短圆上正密度算子的局部响应。第 4 节给可允许反号的冷端条件，第 5 节给小盒端已知的相反符号。

## 1　两个方向的正交投影

先固定原格。用 [短圆对径根核 (8)](LOCAL.md) 作 Hilbert–Schmidt 单位向量
\[
       B=A,\quad B'=\sqrt X\,A^2,\qquad
       \langle B,B'\rangle_{\rm HS}=\sqrt Q=r .
\]
本节的 \(B'\) 仅表示第二个单位向量。设 \(0<Q<1\)，作
\[
       \rho_0=\frac{(B-rB')^2}{\delta},\qquad
       \rho_1=\frac{(B'-rB)^2}{\delta}.
                                                                    \tag{75}
\]
两个平方都是算子乘积，分子分别来自 \(B\) 对 \(B'\)、\(B'\) 对 \(B\) 的正交投影余项。两者均为非负、迹一、与原转移交换的密度算子，满足
\[
              \rho_0-\rho_1=B^2-(B')^2 .
\]
实表上 \(\delta>0\) 由同一空间的正时热迹有限、短时热迹无界得到。每个固定物理紧段上 \(Q,\delta\) 都有正下端，原格读数最终也非退化。

对一层空间片上的有界函数 \(O\)，取 \(\langle O\rangle_j=\operatorname{Tr}(\rho_j O)\)。对占用若干时间层的局部 \(L\)，定义对应的同一个**线性插入**如下。普通转移为 \(T\)，短臂为 \(T^{n/2}\)。将短臂中点的 \(L\) 插到该核路径积分，得 \(J_L\)。在
\(\operatorname{Tr}(B^2),\operatorname{Tr}(BB'),\operatorname{Tr}((B')^2)\)
中各把一个 \(T^{n/2}\) 换成 \(J_L\)，三份插入的值依次是
\(\mathbb E_1 L,r\mathbb E_{3/2} L,\mathbb E_2 L\)。
由 (75) 线性组合得
\[
   \langle L\rangle_0=
       \frac{\mathbb E_1 L-2Q\mathbb E_{3/2}L+Q\mathbb E_2 L}{\delta},
   \qquad
   \langle L\rangle_1=
       \frac{\mathbb E_2 L-2Q\mathbb E_{3/2}L+Q\mathbb E_1 L}{\delta}.
                                                                    \tag{76}
\]
这与单层函数的定义相容，因可在时间迹中循环移动插入的位置。对跨时间层的 \(L\)，(76) 定义插入，**不宣称**它在路径空间是正测度。特别是 (75) 的非负性不能用来给 (76) 中的有号组合强定符号。短臂端点给定后内部仍用同一原律，所以 (11) 的 Haar 分部可逐项进行。

## 2　两条尺度导数闭合

令
\[
     \eta_j=c_G nV\{\mathbb E_1 L-\langle L\rangle_j\},\qquad
     \eta_0=\frac Q\delta(2C_{3/2}-C_2),\qquad
     \eta_1=\frac{2Q C_{3/2}-C_2}{\delta}.
                                                                    \tag{77}
\]
单一正 Casimir 且无平凡子空间时，\(\eta_0\) 还有直接的力平方式。写 \(F=\sum_{e:\,z_0\to z_0+\hat\mu}|\nabla_e S|^2\)，则
\[
 \eta_0=\frac{c_G\beta nV Q}{4 C_\rho\delta}
       \left(\mathbb E_1 F-2\mathbb E_{3/2}F+\mathbb E_2 F\right).
\]
由此能区分力平方的时间二差和面价的时间二差，后者在 (77) 前带负号。多 Casimir 与有限分支用 [LOCAL (11)](LOCAL.md)。

按 (9)、(71)，有 \((\log X)'=-2C_2\) 与 \((\log Q)'=3C_{3/2}-2C_2\)。由 (77) 得
\[
   \boxed{\quad
       (\log X)'=2(\eta_1-\eta_0),\qquad
       2 Q'=(3-4Q)\eta_0+Q\eta_1 .
    \quad}                                                         \tag{78}
\]
写成两个标量原函数，更能看清各自的作用方向。取
\[
       R=Q X^{-1/4},\qquad P=(4Q-3)/X .
\]
这里 \(P\) 是短圆纯度的一个组合，与压强分开。逐项消去另一个作用差后
\[
   \boxed{\quad
       R'=\tfrac32 X^{-1/4}\delta\eta_0,\qquad
       P'=6X^{-1}\delta\eta_1 .
   \quad}                                                         \tag{79}
\]
特别 \(P=4(\operatorname{Tr}A^3)^2-3\operatorname{Tr}A^4\) 是核的多项式，而 \(R\) 始终严格正，\(R\le X^{-1/4}\)。两式的右端均可按 (77) 消掉小分母 \(\delta\)。

所有导数已逐格证明。实表的 \(C_t\) 取 [PROJECTION (17)](PROJECTION.md)，在实表上再按 (77) 定义 \(\eta_j\)，则 (78)、(79) 精确成立。**任意相乘的裸导数并未假定有极限。** (79) 右端或 (80) 右端的完整带权组合也可逐格先积分再取限，因相应原函数在固定紧段上一致收敛。

## 3　直接读成谱能量的漂移

沿用 [PROJECTION §2](PROJECTION.md)，取
\(\omega_i=uE_i(u^3)/2,\ w_i=e^{-\omega_i},\ p_i=w_i/K_1,\ y_i=K_1w_i/K_2\)，\(K_t=\sum w_i^t\)。两只正密度的谱概率为
\[
       v_{0i}=\frac{p_i(1-\sqrt{Q y_i})^2}{\delta},\qquad
       v_{1i}=\frac{p_i(\sqrt{y_i}-\sqrt Q)^2}{\delta}.
\]
把 \(C_t=\mathbb E_p\omega'-\mathbb E_t\omega'\) 代入 (77)，得
\[
      \eta_j=\sum_i(v_{ji}-p_i)\omega_i'
                     \quad\text{几乎处处}.
\]
因此 \(\eta_0>0\) 需要以 \(v_0\) 取样的无量纲能量增长快于普通短圆的平均。首根整体平移的导数严格相消。此式无须选一根受解析延拓的本征向量，所有相等的有序根在可微处速度相同。

## 4　一项时间二差的长程条件

有
\[
    H_*=-4\log R=\log X-4\log Q=4H_{3/2}-3H_2\ge\log X,\qquad
    H_*'=-6\frac{\delta}{Q}\eta_0
        =6(C_2-2C_{3/2}).                                          \tag{80}
\]
例如从某个起点起 \(\eta_0\ge0\) 且 \(\int^\infty\eta_0=\infty\)，即足以推出共同正隙。不需 \(\eta_1\) 的符号。确实由 (79) 有 \(R\ge R(0)>0\)，故 \(X\le R(0)^{-4}\)。无共同隙时 [TRIANGLE §2](TRIANGLE.md) 的 \(\delta\ge c X^{-7}\) 给 \(\delta\) 一致正下端，违反 (80) 和 \(H_*\ge0\)。允许在实表上重择起点为 \(x=0\)。若用 \(\eta_1\) 的同一条件，则还要在起点有 \(Q>3/4\)，再用 (79) 的第二式和 \(P\le X^{-1}\)。

一个允许反号的版本是
\[
        \tfrac32\int_0^\infty \delta(\eta_0)_-\,dx < R(0),
               \qquad \int_0^\infty(\eta_0)_+\,dx=\infty .
\]
负部指 \((z)_-=\max(0,-z)\)。由 \(X^{-1/4}\le1\)，(79) 首式仍让 \(R\) 有正下端。若无隙，则 \(X^{-1/4}\delta\) 亦有正下端，正部将使 \(R\) 超过 1。这里的量都在实表上取。

还可在每条前缀中完整保留符号，不要求上述负部可积。固定 \(\theta>0\) 并采用 [TRIANGLE (65)](TRIANGLE.md) 的上游条件。若无共同隙，有
\[
 \boxed{\quad
  \lim_{\rm orig}\sup_{0\le z\le Y}
    \int_0^z\big[\theta\delta_{\rm raw}
              +6(C_{2,\rm raw}-2 C_{3/2,\rm raw})\big]\,dx
   \ge \log Y+(\theta c_1-1)\log\log Y-O_\theta(1).
 \quad}                                                           \tag{81}
\]
证明与 (72) 相同，因为 \(H_*\ge\log X\)，(80) 左端是原格上精确的原函数。具体令左端加 \(H_*(0)\) 为 \(L_*\)，则
\(\log X(x)+\theta\int_0^x\delta\le L_*\)。在 \(L_*<2\log Y\) 时，区域 \(X\le\sqrt Y\) 上 \(\int U\le2\sqrt Y\log Y/\theta\)，其余区域由 (68) 给 \(\int U\le C_\theta e^{L_*}(\log Y)^{-\theta c_1}\)，再用 (65) 第二项的逆否即可。

## 5　小盒端两种正密度的符号确实相反

采用 [PROJECTION §3](PROJECTION.md) 的热端前提，设 \(d=\dim_{\mathbb R}G\ge3,\ h=\log(1/u)\)。令
\(q=\lim Q=L(1/2)^2/L(1)\)，其中 \(L\) 是该页的热谱拉普拉斯变换。
Gamma 因子贡献 \((8/9)^{3d/2}\)，每个独立振子的比值由 Cauchy 至多为一，所以
\[
       0<q\le(8/9)^{3d/2}<3/4 .
\]
由 \(h C_{3/2}\to d/6,\ h C_2\to d/4\) 逐项代入
\[
  \boxed{\quad
      h\eta_0\to\frac{d q}{12(1-q)}>0,\qquad
      h\eta_1\to\frac{d(4q-3)}{12(1-q)}<0 .
  \quad}                                                          \tag{82}
\]
在 \(d=3\) 时，[有理区间复算](check.py) 给
\(0.068240320<q<0.068240321\)。故在已知热端，(79) 第一式的方向吻合第 4 节的初始需要，第二式的方向相反。两种谱概率都来自同一正热核，也都消去真空导数。由其正性直接猜测二者有同向单调性会与 (82) 冲突。这里没有把任何小盒符号延续至冷端，(81) 也未在真实历史上得到上端。
