# 定时最小作用的二阶离散与原边采样

沿 [MINIMUM](MINIMUM.md) 的 \(U_T=m^{-2}+(mT)^{-1}\)，时长 \(T>0\)，\(n\ge1\)，\(\Delta=T/n\)。固定一份被 \(\zeta\) 保持的平坦分支，也可在同一组保持分支上逐支比较后取小。将真实连续最小作用简记为 \(I\)。对分支内的商点，令 \(d_Q=d_{\rm aff}\) 为 [DISTANCE (1498)](DISTANCE.md) 的内在距离。定义
\[
 I_\Delta=
   \min_{\substack{q_0,\ldots,q_n\\q_n=\zeta q_0}}
       \left\{\sum_{j=0}^{n-1}\frac{d_Q(q_j,q_{j+1})^2}{2\Delta}
                       +\Delta\sum_{j=0}^{n-1}D(q_j)\right\}.
\]
因商空间紧，故极小值存在。则
\[
 \boxed{\quad
   \frac{I}{1+C\Delta^2/m^2}\le I_\Delta
       \le I+C V T\,U_T^2\,\Delta^2/m^2,\qquad
   |I_\Delta-I|\le C V T\,U_T^2\,\Delta^2/m^2 .
 \quad}                                                            \tag{1541}
\]
特别在 [STEP](STEP.md) 的尺度 \(T=\tau M,\ L_i=M r_i\) 且参数正紧时，误差为 \(O(\Delta^2/M^2)=O(n^{-2})\)，即 \(\Delta=o(1)\) 就能保留严格的 \(M^{-2}\) 修正。

## 1　离散路与连续路的两向比较

下端只用逐段匀速内在测地线。在 (1479) 中可用一根实直线实现每一小段。由 (1506) 的半凸性，对 \(v_j=d_Q(q_j,q_{j+1})/\Delta\)，该段势积分至多
\[
    \frac{\Delta}2\big(D(q_j)+D(q_{j+1})\big)
                              +C\Delta^3 v_j^2/m^2 .
\]
端点势在整个时间缝相等，动能积分精确。故 \(I\le (1+C\Delta^2/m^2)I_\Delta\)，未对离散极小路预设速度界。

上端取 (1511) 的任一真实最优提升。其投影节点的离散动能至多连续动能。记 \(f(t)=D_A(x(t))\)，则 \(f\) 按 (1512) 是 \(T\) 周期函数，且在分布意义下
\[
    f''\ge -B,\qquad B=C V(U_T^2/m^2+m^{-6}),
           \qquad \|f''\|_{{\rm TV}(\mathbb R/T\mathbb Z)}\le 2BT .
                                                                    \tag{1542}
\]
证明时可在实空间卷积 \(D_A\)。磨光势保留 (1506) 的带权斜率和 Hessian 下界。沿 \(C^{1,1}\) 的实路求二阶导，Hessian 项至少
\(-C|\dot x|_a^2/m^2\)，加速度项至少 \(-A_D|\ddot x|_a\)。用 (1511) 后令磨光半径趋零即得。故 \(f''+B\) 是非负测度，而周期二阶导数的总质量为零，得到变差界。无需绕开色零模，也无需对其二阶导数逐项求绝对值。

每段的梯形求积差为对 \(f''\) 积分核 \((t-a)(b-t)/2\)，\(b-a=\Delta\)，约定差为梯形和减积分。核在端点为零，若分点有原子也适用，可先对 \(f\) 作周期卷积再取极限。故
\[
 \left|\Delta\sum_{j=0}^{n-1}D_A(x(j\Delta))-\int_0^T f(t)\,dt\right|
                         \le BT\Delta^2/4 .                         \tag{1543}
\]
于是上端成立。最后用 (1509) 的 \(I\le C V T U_T^2\) 从下端得同一加性误差。

## 2　保末规变的实际格逼近

以 \(x_\Delta\) 为实提升 \(x\) 在任意分割上的分片线性插值，最大步长不超过 \(\Delta\)。保持两端实值和 (1484) 的同一份站点规变，则
\[
 \begin{split}
 \sup |x_\Delta-x|_a&\le A_D\Delta^2,\qquad
     \|\dot x_\Delta-\dot x\|_{L^\infty_a}\le A_D\Delta,\\
 0\le\mathcal A_T(Y(x_\Delta))-I&\le C V T\Delta^2/m^6 .
 \end{split}                                                       \tag{1544}
\]
各段速度是原速度的均值。由 (1511) 得前两式，动能只会下降，势积分的代价至多 \(T A_D^2\Delta^2\)。若要保持任意一份实际最小路的真实端点，先把 [ACTUAL (1517)–(1519)](ACTUAL.md) 的全部分点加入分割，在每个闭段用对应的固定站点规变。所有分点的实际值也原样保留，(1544) 的作用界不变。

对任意一份实际极小路 \(X\)，还可直接测量均匀时刻 \(X_j=X(j\Delta)\) 的**原矩阵弦长**。以价格归一实内积取弦长，得
\[
 \left|\sum_{j=0}^{n-1}\frac{|X_{j+1}-X_j|^2}{2\Delta}
           +\Delta\sum_{j=0}^{n-1}\mathcal D(X_j)-I\right|
       \le C V T\Delta^2
              \left(U_T^4+U_T^2/m^2+m^{-6}\right).                 \tag{1545}
\]
确实每段弦速度是环境速度均值，动能差精确为速度减均值的二次积分的一半。由 (1520) 后的矩阵加速度上端，这一差求和至多 \(C V T\Delta^2(U_T^4+m^{-6})\)。势仍是同一 \(f\)，代入 (1543)。这里按极小路采样。若先在任意离散表上用弦距最小化，(1545) 没有为该不同问题提供下界。
