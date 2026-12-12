# 变化底表上破缺频率的迹

沿 [LINE](LINE.md) 与 [STEP (1318),(1322)](STEP.md) 的右平凡化。定义
\[
       (T_i v)(x)=\operatorname{Ad}_{A_{x,i}}v(x+\hat i),\qquad
       D_i=I-T_i,\qquad
       \Delta_A=D_A^*D_A=\sum_{i=1}^3(2-T_i-T_i^*)
            \quad\text{在 }\mathfrak m^V .
                                                                    \tag{1324}
\]
这里 \(i\) 在三个方向上取值。只对实际的破缺表示 \(\operatorname{Ad}(H)|_{\mathfrak m}\) 取迹，实维数 \(Q\)；复化后取全部共轭角，不能再倍乘二。若
\(\Delta_A\succeq\mu^2 I,\ 0<\mu\le1\)，且
\(q(A)=\max_f |P_f(A)-I|\le c\mu^2\)
对足够小的固定 \(c\)，则
\[
 \boxed{\quad
      |F_b(A)-\operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)|
                 \le C\, R(A)^2/\mu^3 .
       \quad}                                                       \tag{1325}
\]
右端仅用总磁弦平方，常数与体积和长宽比无关。对 (1301) 中的内域，\(\mu=c'\theta/m\)，(1305)、(1319) 给出全部假设，所以余量至多
\(P(L)h^{1971/1000}\)。平坦时该式为精确等式。

## 1　真实面微分的对角块

记
\(\mathcal R_{ij}=T_iT_jT_i^*T_j^*\)，是逐点的 \(\operatorname{Ad}_{P_{ij}(A)}\)。对一张先 \(i\) 后 \(j\) 的面，
\[
 (C_A u)_{ij}=u_i+T_i u_j-\mathcal R_{ij}(u_j+T_j u_i),
 \qquad
 (C_A D_A v)_{ij}=(I-\mathcal R_{ij})v .
                                                                    \tag{1326}
\]
第一式在两个正向乘积 \(P_{ij}=(A_i A'_j)(A_j A'_i)^{-1}\) 上直接求导；第二式可代入或由顶点规变求导。故
\[
 \|C_A D_A\|_{\rm op}\le C q(A),\qquad
             \|C_A D_A\|_{\rm HS}\le C R(A).
\]
\(\rm HS\) 表不按维数归一的 Hilbert–Schmidt 范数。两界分别用每点的三个面和全部面弦平方之和。

在破缺边表上令 \(K=C_A^*C_A+D_A D_A^*\)。其三个对角块精确为
\[
        K_{ii}=T_i\Delta_A T_i^*,\qquad
        K=K_0+U,\qquad K_0=\bigoplus_i T_i\Delta_A T_i^*,
       \qquad
       \|U\|_{\rm op}\le Cq(A),\quad
       \|U\|_{\rm HS}\le C R(A).
                                                                    \tag{1327}
\]
确实每个 \(j\ne i\) 的面可以让 \(i\) 先行，反向只将其面微分左乘一个正交矩阵。其 \(ii\) 块为
\((I-\mathcal R_{ij}T_j)^*(I-\mathcal R_{ij}T_j)=T_i(2-T_j-T_j^*)T_i^*\)，因为 \(\mathcal R_{ij}T_j=T_i T_jT_i^*\)。再加 \(D_iD_i^*\) 即得第一式。对非对角块，先把 (1326) 中的 \(\mathcal R_{ij}\) 换为 \(I\)，所产生误差的两种范数受 \(Cq(A),C R(A)\) 控制。余下块为
\(D_iD_j^*-D_j^*D_i\)，也是由 \(\mathcal R_{ij}-I\) 经正交乘子得到，故有同样的上界。特别 \(K\succeq\mu^2 I/2\)。这一步不要求 \(T_i\) 两两对易。

## 2　迹对数的两次比较

令 \(\lambda(t)=2-2\cos t\)。一维恒等式
\[
   \omega(s)=\int_{-\pi}^{\pi}
                   \log(s+\lambda(t))\,\frac{dt}{2\pi},\qquad s>0
                                                                    \tag{1328}
\]
由 \(s+\lambda(t)=e^{\omega(s)}|1-e^{-\omega(s)+it}|^2\) 及绝对收敛的对数级数得到。故对 \(K\) 与 \(K_0\) 作迹差，只须对
\(B=(K_0+\lambda I)^{-1/2}U(K_0+\lambda I)^{-1/2}\)
积分 \(\log\det(I+B)\)。由 (1327) 可令 \(\|B\|_{\rm op}\le1/2\)，且对角块全为零。因此
\[
  |\log\det(I+B)|\le C\|B\|_{\rm HS}^2
       \le C\,R(A)^2/(\mu^2+\lambda)^2.
\]
用 \(\lambda(t)\ge c t^2\) 于 \([-\pi,\pi]\) 积分得
\[
     |\operatorname{Tr}\omega(K)-3\operatorname{Tr}\omega(\Delta_A)|
                  \le C R(A)^2/\mu^3 .
                                                                    \tag{1329}
\]

再按 \(\mathscr P_A\) 与 \(\operatorname{im}D_A\) 分裂，令
\(W=D_A\Delta_A^{-1/2}\) 为站点至规像的等距映射，
\(C_1=C_A|_{\mathscr P_A},\ C_2=C_A W\)。则
\[
    K=\begin{pmatrix}
       C_1^*C_1 & C_1^*C_2\\
       C_2^*C_1 & \Delta_A+C_2^*C_2
      \end{pmatrix},
    \qquad \|C_2\|_{\rm HS}^2\le C R(A)^2/\mu^2 .
\]
对 \(K+\lambda I\) 先消去第一块。余下 Schur 补为
\[
    \Delta_A+\lambda I+
       C_2^*\left(I-C_1(C_1^*C_1+\lambda I)^{-1}C_1^*\right)C_2 .
\]
括号在 \(0\) 和 \(I\) 之间，因 \(C_1^*C_1\succeq\mu^2 I/2\)，也允许 \(\lambda=0\)。所以该 Schur 补的对数行列式与
\(\log\det(\Delta_A+\lambda I)\) 的差非负且至多
\(C R(A)^2/(\mu^2(\mu^2+\lambda))\)。这用正矩阵的 \(\log(1+x)\le x\)，没有给两块之间的混合项再付一次最小谱隙。由 (1328) 及
\(\int_{-\pi}^{\pi}(\mu^2+\lambda(t))^{-1}dt\le C/\mu\)，得
\[
  0\le\operatorname{Tr}\omega(K)-2F_b(A)-
                \operatorname{Tr}\omega(\Delta_A)
                 \le C R(A)^2/\mu^3 .
                                                                    \tag{1330}
\]
联合 (1329) 即证 (1325)。三维的系数一来自三份边方向减一份规方向，再除二。相同证明在固定空间维数 \(d\ge2\) 时给出 \((d-1)/2\) 的系数。

上述迹恒等式只涉及每个 \(A\) 的实际矩阵。它不在两个相邻截面间选择共同本征基，也不把变化的 \(H\) 表换成常值背景。
