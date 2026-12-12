# 同一时间规的非线性估计与宽矩形

采用 [LINEAR](LINEAR.md) 的原作用和共同时间运输。本页先写工具侧提出的双半核归一，再将其用于任意空间开路和可收缩矩形。没有把开路当作独立的物理激发。

## 1　由平滑观测得到逐场的指数费用

固定环境实函数 \(g\)，可取有界可测或全局 Lipschitz。写
\[
  \widehat g(X)=E_\xi g(X+\xi/\sqrt\beta),\qquad
  m_\pm(X)=E_\xi\exp[\pm(g(X+\xi/\sqrt\beta)-\widehat g(X))] .
\]
\(\xi\) 为环境正交坐标的标准高斯，含全部边。令
\[
 a_X(z)=v_X(z)\frac{\exp[(\widehat g(X)-g(z/\sqrt\beta-X))/2]}
                             {\sqrt{m_-(X)}},\qquad
 b_X(z)=v_X(z)\frac{\exp[-(\widehat g(X)-g(z/\sqrt\beta-X))/2]}
                             {\sqrt{m_+(X)}} .
\]
按 \(v_Xv_Y\) 归一改权后，\(z/\sqrt\beta=X+Y+\xi/\sqrt\beta\)。特别地，第一半核的参数 \(z/\sqrt\beta-X\) 落在 \(Y\) 的加噪值上。用 Jensen 和 Cauchy 分别给
\[
 \begin{split}
 \langle a_X,b_Y\rangle &\ge
     \mathcal K(X,Y)\,e^{\widehat g(X)-\widehat g(Y)}
                       [m_-(X)m_+(Y)]^{-1/2},\\
 0\le\langle a_X,a_Y\rangle,\ \langle b_X,b_Y\rangle
                                  &\le\mathcal K(X,Y).           \tag{5}
 \end{split}
\]
同侧两项先取 Cauchy 再合并，分母虽交替使用 \(X,Y\)，乘积恰相同。线性 \(g\) 时异侧 Jensen 的随机差是常数。

给每一步各一个固定 \(g_j\)。同侧核是特征 Gram，按逐点非负比较计算其 \(L\) 次迹，上端为 \(\operatorname{Tr} T^L\)。异侧核逐点放大每一步，经原路径积分保正序。沿 [LINEAR (2)](LINEAR.md) 的 Schatten 估计得
\[
 E\exp\left\{\sum_{j=0}^{k-1}\left[
  \widehat g_j(X_j)-\widehat g_j(X_{j+1})
   -\tfrac12\log m_{j,-}(X_j)-\tfrac12\log m_{j,+}(X_{j+1})\right]\right\}
    \le\mathcal R_L^{k/L}.                                       \tag{6}
\]
若每个 \(g_j\) 在环境的顶点规范作用下不变，式中 \(\widehat g_j,m_{j,\pm}\) 在原场也不变。可先将每个核左右都作 Gauss 平均，逐点支配保留。于是各同侧成本计算只用 \(\operatorname{Tr}P T^L\)，右边为一。一般开路要保留 (1) 给出的比值。

高斯指数矩估计给 \(\log m_{j,\pm}\le \operatorname{Lip}(g_j)^2/(2\beta)\)。例如将末值的条件均值按标准 Brownian 时间从 0 移至 1。其导数为余时高斯平滑后的梯度，模至多 \(\operatorname{Lip}(g_j)/\sqrt\beta\)，指数鞅给该上端。于是
\[
 \log E\exp\sum_{j<k}(\widehat g_j(X_j)-\widehat g_j(X_{j+1}))
 \le (k/L)\log\mathcal R_L+
                   {1\over2\beta}\sum_{j<k}\operatorname{Lip}(g_j)^2. \tag{7}
\]
仅假设原群上有小梯度而不说明环境延拓，不能直接套用此式。

## 2　全矩阵的极分解截断消掉路径延拓偏差

在归一实 Hilbert–Schmidt 度量下，令 \(C\) 为算子范数至多一的闭凸球，取
\(\phi(Z)=\operatorname{proj}_C(2Z)\)。它是 2-Lipschitz，左右乘任意酉阵均等变。在 \(Z\) 的最小奇异值大于 \(1/2\) 时，\(\phi(Z)\) 恰为极分解的酉矩阵。对实表示也可直接在全复矩阵空间操作。辅助噪声在这个**全环境空间**中选取，沿用同一归一化。

对任意酉阵 \(U\)，有
\[
 E_\xi\phi(U+\xi/\sqrt\beta)=r_\beta U,\qquad
              1-C_q/\beta\le r_\beta\le1 .                          \tag{8}
\]
左不变性只需证 \(U=I\)，这时共轭等变性使期望为标量，取共轭转置说明其为实数。在 \(I\) 的固定邻域内作极分解映射的二阶 Taylor 估计，中心球内线性项积分为零，其余用二阶矩。球外用算子范数上界及高斯尾。亦可直接用 \(\|\phi(I+\xi/\sqrt\beta)-I\|^2\le4\|\xi\|^2/\beta\)，再在酉事件上写成二倍实迹亏损。

取一条 \(m\) 步空间路径，每一根无向边最多一次，可任意正反取向。用 \(Q(X)\) 表其有序积。对环境测量，将每个因子替换为 \(\phi(Z_e)\) 或其共轭转置，取积后与单位环境矩阵 \(d\) 取实内积，得到 \(g(Z)\)。逐因子望远镜和相邻因子的算子范数上端给 \(\operatorname{Lip}(g)\le2\sqrt m\)。同一条路径的环境噪声独立，故
\[
                      \widehat g(X)=r_\beta^m\langle d,Q(X)\rangle.
\]
于是只要 \(m\le C\beta\)，\(r_\beta^m\) 便有共同正下界。将 \(g\) 乘任意实数后在 (7) 中沿 \(k\) 步保持不变，得到
\[
 \log E\exp[\lambda\langle d,Q(X_0)-Q(X_k)\rangle]
     \le(k/L)\log\mathcal R_L+
                    {2\lambda^2 km\over \beta r_\beta^{2m}} .
\]
对所有 \(1\le k,m<L\) 和固定 \(1\le p<\infty\)，原矩形环路满足
\[
               \boxed{\quad
          E|I-U_{k,m}|^p\le C_{p,G}\min\{1,(km/\beta)^{p/2}\}.
                        \quad}                                    \tag{9}
\]
当 \(km\le\beta\) 时取 \(C=1\)，对有限个矩阵坐标按 (3) 优化和积分。时间规下闭路的弦长就是两条同框架的空间开路之差的模。\(km>\beta\) 时直接用紧性。不需要在已存在环路张量上对高度求导。这里的面积仅是短环波动的上端，不能用来推面积律下界。

## 3　多路径和时间表

对同一片中多条路径，若每条边被至多 \(m_*\) 条路径使用，对第 \(i\) 条长 \(m_i\) 的路径取系数 \(\lambda_i\) 和单位环境方向 \(d_i\)，则其加权和的环境 Lipschitz 常数平方至多
\(4m_*\sum_i m_i|\lambda_i|^2\)。证明在每个坐标先对经过该边的项作 Cauchy，再把各边的平方相加。配合 (7) 允许在时间上改变系数以及族的支撑。若同一条路径内重复使用同一根边，(8) 不能按出现次数相乘。各条路径之间有共享链接则不影响**线性和**，但其费用仍要计 \(m_*\)。
