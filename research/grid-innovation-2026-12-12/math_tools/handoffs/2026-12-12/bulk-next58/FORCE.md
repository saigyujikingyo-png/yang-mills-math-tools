# 粗直边有效作用的提升、条件力和弱导数

本页只用原 Wilson 作用 \(S=\sum s_p\)、乘积 Haar、[SKELETON §3](SKELETON.md) 的粗直边乘积 \(Q\) 及条件换元。不需要任何坏场估计。粗律 \(\nu\) 对粗边乘积 Haar 的密度写为 \(e^{-V}\)。它在固定有限格上光滑严格正，直接由该换元对紧空间积分即可。

记 \(D_{j,A}\) 为粗边 \(j\) 的 \(Q_j\mapsto e^{tA}Q_j\) 导数，采用单位四元数的标准 Lie 代数范数。简单指标 \(i\) 表示边和一个正交基方向。\(D\) 为这些导数组成的向量，\(D_\nu^*\) 为加权伴随。设每条粗直边的长度 \(m_j\in[s,2s]\)。

## 1　原小边上的等分提升

对常向量 \(a=(a_j)_j\)，在第 \(j\) 条粗边第 \(h\) 个小边上，令 \(P_{j,h}\) 为其前 \(h\) 根小边的乘积，\(h=0,\ldots,m_j-1\)。在该小边取左旋方向
\[
          (Y_a)_{j,h}=m_j^{-1}\operatorname{Ad}_{P_{j,h}^{-1}}a_j .
\]
其余边为零。该向量场相对原乘积 Haar 散度为零，每个系数只读本边之前的小边。其流的第 \(h\) 个前缀精确变成
\(e^{t h a_j/m_j}P_{j,h}\)。所以 \(Y_a\) 推到粗边恰为 \(D_a=\sum_j D_{j,a_j}\)，沿自身流每个小边的左旋方向恒定。特别地
\[
  \|Y_a\|^2=\sum_j |a_j|^2/m_j,\qquad
             |Y_a^2 S|\le C\sum_j |a_j|^2/m_j .                    \tag{49}
\]
第二条因为每张面上沿恒定左旋的二阶导数由四个方向的平方和控制，而每边只接触六张面。无需在分摊过程中选择小角支。

对原场光滑函数 \(f\)，通过原 Haar 分部积分对 \(Q\) 条件化得到
\[
 \begin{split}
 D_a V&=E_\mu[\beta Y_a S\mid Q],\\
 D_a E_\mu[f\mid Q]&=E_\mu[Y_a f\mid Q]
                         -\operatorname{Cov}_\mu(f,\beta Y_a S\mid Q).
 \end{split}                                                       \tag{50}
\]
例如用任意光滑粗测试函数 \(g\)，将 \(E[(D_a g)(Q)f]\) 写为
\(E[g(Q)(\beta f Y_a S-Y_a f)]\)。先取 \(f=1\)，再取一般 \(f\) 即得两式。对复值输入，力为实值，按两实分量理解。

## 2　有效 Hessian 与条件热噪声

记 \(\mathcal C(Q)\) 为所有 \(\beta Y_i S\) 的条件协方差矩阵。由 (49)–(50)，有
\[
     D_a^2V=H_Q[a,a]-\langle a,\mathcal C(Q)a\rangle,\qquad
     H_Q[a,a]=E_\mu[\beta Y_a^2 S\mid Q],\quad
     |H_Q[a,a]|\le C\beta\sum_j |a_j|^2/m_j.                         \tag{51}
\]
这给出**上**曲率界。它容许条件力协方差造成很负的粗 Hessian。

若 \(a\) 只支于一组粗边 \(I\)，可固定组外的任意粗边，记组内条件期望为 \(E_I\)。因常旋转方向对组内 Haar 散度零，故
\[
 E_I\left[|D_aV|^2+\langle a,\mathcal C(Q)a\rangle\right]
                   =E_I H_Q[a,a]\le C\beta\sum_{j\in I}|a_j|^2/m_j .
                                                                    \tag{52}
\]
同样将 \((D_a V)^{2k-1}\) 作分部积分，
\(E_I(D_a V)^{2k}\le (2k-1) C\beta(\sum |a_j|^2/m_j) E_I(D_a V)^{2k-2}\)。
也可直接对 \(e^{\lambda D_a V}\) 积分得到
\[
             E_I e^{\lambda D_a V}
                  \le\exp(C\lambda^2\beta\textstyle\sum |a_j|^2/m_j).
\]
单粗边在固定其余粗边时，条件密度相对 Haar 的上确界至多 \(C(1+\beta/s)^{3/2}\)。确实，从条件密度最大点沿任一最短测地线，(51) 令半径 \(c(1+\beta/s)^{-1/2}\) 球内的密度至少为最大值的固定比例，归一化即可。这些结论均不要求下曲率正号。

## 3　条件力矩阵作用于随机方向

对任意粗场光滑实向量场 \(A\)，有
\[
 \boxed{\quad
  \|D_\nu^* A\|_{2,\nu}^2+E_\nu\langle A,\mathcal C A\rangle
      \le 2E_\nu\|D A\|^2+C(1+\beta/s)E_\nu|A|^2 .
 \quad}                                                           \tag{53}
\]
证明写 \(D_i^*=-D_i+D_iV\)。用
\([D_i,D_j^*]=-[D_i,D_j]+(D_iD_j V)\)，展开
\[
 \|D_\nu^* A\|_2^2
   =\sum_{ij}E_\nu\big[(D_j A_i)(D_i A_j)
          -A_i[D_i,D_j]A_j+A_iA_j D_iD_j V\big].
\]
第一项至多 \(E\|DA\|^2\)。Lie 括号只在同一条边的三个方向之间出现，结构常数有绝对上界，故第二项至多
\(E\|DA\|^2+C E|A|^2\)。最后一项逐点用 (51)，注意系数 \(A_i A_j\) 已在导数外。得到 (53)。这不需要以固定方向的 (52) 代替随机方向。

以 \(M=E_\mu[F\mid Q]\)，\(\delta=\|F-M(Q)\|_{2,\mu}\)。令 \(D_{\rm sk}\) 表示原骨架全部小边的梯度。由 (50) 的条件协方差 Cauchy 和 (53)，
\[
 \begin{split}
 |\langle DM,A\rangle_\nu|
 &\le s^{-1/2}\|D_{\rm sk}F\|_{2,\mu}\|A\|_{2,\nu}\\
 &\quad+\delta\left(2\|DA\|_{2,\nu}^2+
                           C(1+\beta/s)\|A\|_{2,\nu}^2\right)^{1/2}.
 \end{split}                                                       \tag{54}
\]
第一项用各粗边的小边彼此不交及 (49)。特别在 \(s\le\beta\) 时，
\[
 \frac{s}{\beta}
 \sup_{A\ne0}\frac{|\langle DM,A\rangle_\nu|^2}
                 {\|A\|_{2,\nu}^2+(s/\beta)\|DA\|_{2,\nu}^2}
             \le C\left(\beta^{-1}\|D_{\rm sk}F\|_{2,\mu}^2+\delta^2\right).
                                                                    \tag{55}
\]
对 [SKELETON (31)](SKELETON.md) 的两缝读数，右端由 [HEAT (47)](HEAT.md) 得到 \(o_R(a)\)。这里使用的是**原粗律**上的弱导数范数，未把测试向量场的一阶导数项略去。

另有逐点的带矩阵权版本。对任意 \(\lambda>0\)，
\[
 \langle DM,(I+\lambda\mathcal C)^{-1}DM\rangle
   \le s^{-1}E_\mu[\|D_{\rm sk}F\|^2\mid Q]
                   +\lambda^{-1}\operatorname{Var}_\mu(F\mid Q).
                                                                    \tag{56}
\]
对任意向量 \(a\) 在 (50) 使用条件 Cauchy，再把两项视为二分量内积，分母正是
\(|a|^2+\lambda\langle a,\mathcal C a\rangle\)。取上确界得 (56)。矩阵权容许条件力在某些方向上很大，不能用它直接得到无权的耗散下界。
