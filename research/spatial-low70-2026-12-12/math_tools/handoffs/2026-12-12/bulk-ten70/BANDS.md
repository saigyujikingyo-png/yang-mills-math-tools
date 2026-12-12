# 平滑动量约束与缓增比例

本页及 [TRIAL](TRIAL.md) 是附加结果。[固定比例的主结论](ASPECT.md) 只需固定 \(B\)，可以不加下列多层约束。这里 \(A\) 仍固定，图心及角半径如 [ASPECT §1](ASPECT.md)。放宽 (956) 为
\[
  K_-\le m\tau,\qquad K=\max(1,m\tau),\qquad
        K^5\ell^{3/2}/\sqrt m=o(1),\qquad
        B=C_B K^2,\qquad \epsilon=\tau\sqrt{m\ell}.                   \tag{991}
\]
\(K_->0\)，\(C_B\ge1\) 为任意充分大的固定数。下列常数独立于变化的 \(K,m,B\)，允许依 \(A,K_-\)、图、\(C_B\) 及指定概率幂。特别 (991) 允许 \(K=o(m^{1/10}/\ell^{3/10})\)。只主张原概率覆盖、规范体积及试分布支撑，不把固定低维的积分误差常数视为已经一致。

## 1　平滑低通

取 \(0\le\chi\le1\) 光滑，在 \([0,1]\) 为一、在 \([2,\infty)\) 为零，令
\[
       M_t=\chi(m\kappa/t),\qquad
       \mathcal M(z)=
          \max_{t=1,2,4,\ldots\le8m} \frac{m}{\sqrt t}\|M_{2t}z\|_\infty.
\]
\(M_t\) 作用在对应扭转颜色上。对于 \(1\le t\le16m\)，
\[
 \begin{split}
      m\|M_t z\|_\infty &\le C_a\sqrt t\,\mathcal A_{1/2}(z),\\
      |x|=\tau^{-1}\|D_b^{1/2}P_L y\|_2
            &\le C_a B^{3/2}\sqrt{m\ell}
                   \quad\text{对 (967) 的代表成立}.
 \end{split}                                                       \tag{992}
\]
证明令 \(s=\max(1,m/t)\)。光滑核及其一步差的模在最近提升处分别至多 \(C_{a,J}s^{-4}(1+|z|/s)^{-J}\) 和 \(C_{a,J}s^{-5}(1+|z|/s)^{-J}\)，由 (971) 证明中的分部积分和周期像求和，低通在原点光滑而且包含常值。特别 \(\|M_t\|_{p\to p}\le C_a\) 对 \(1\le p\le\infty\) 一致。对 \(z_i\) 沿 \(i\) 轴取长度至多 \(\lceil s\rceil\) 的连续段分组，每段用前缀和的 (957) 和核的上确界加总变差，得到
\[
      \|M_t z\|_\infty
            \le C_a s^{-1}\sqrt{s/m}\,\mathcal A_{1/2}(z).
\]
确实在距离 \(O(s)\) 的盒内有 \(O_a(s^3)\) 根轴线，每根有界段数。距 \(R s\) 的二进远壳多至多 \(C R^4\) 倍段数，核衰减 \(C_J R^{-J}\)，取 \(J>4\) 即可。端点权由同一估计支付。这给 (992) 首行。第二行由 \(\|P_L y\|_2\le\|M_B y\|_2\le C\sqrt N\|M_B y\|_\infty\) 和 (987) 代入 (988) 的第一步。

在 (991) 下原 (967) 的证明逐项仍成立。此时 \(\log\beta\asymp\ell,\ \epsilon\ell=o(1)\)，长度 \(O_A(m)\) 小于 \(\beta\)，稀疏模板数条件不变。式 (972) 中两项余量除以 \(\tau\) 分别至多 \(C_{K_-}K\ell/\sqrt m\) 和 \(C\sqrt\ell/m^{1/4}\)。故常数可与 \(K\) 无关。特别对指定的 \(D>0\)，(992) 第二行除去原概率至多 \(\beta^{-D}\) 后成立。若要求 \(|x|<m^{11/20}\)，只须再假设 \(K^3\sqrt\ell=o(m^{1/20})\)。

## 2　双侧分频

沿用 [JACOBIAN §1](JACOBIAN.md) 的实反对称系数表 \(A_e\) 和 \(P_A\)，长宽比在此节记为 \(A_{\rm asp}\)。有
\[
                \|P_A\|\le C_{S,A_{\rm asp}}\,\mathcal M(A).        \tag{993}
\]
令 \(Q_t\) 为顶点上 \(t/2<m\kappa\le t\) 的正交投影，\(t=1\) 包含 \(0<m\kappa\le1\)。\(t\) 取上面全部二次幂。去常值空间上 \(\sum Q_t=I\)，且 \(\|\Lambda_V^{-1}Q_t\|\le C_S m/t\)。对 \(T=\max(t,t')\)，\(Q_tP_A Q_{t'}\) 只读 \(m\kappa\le 2T\) 的边系数，故可换成 \(M_{2T}A\)。由自伴性把较大 \(t,t'\) 放在输入侧，则
\[
            \|Q_tP_A Q_{t'}\|
                    \le C_S(m/T)\|M_{2T}A\|_\infty
                    \le C_S T^{-1/2}\mathcal M(A).
\]
因 \(\sum_{j\ge0}(2j+1)2^{-j/2}<\infty\)，直接对两个指标求和。固定等变映射（例如 \(y\mapsto\operatorname{ad}y\) 及 (982)）与 \(M_t\) 交换，不损失尺度。另一独立上端为 \(C_S\|A\|_4\)，由顶点 Sobolev 即得。

## 3　允许低频位移的凸域

取
\[
        r_m=C_r B^{3/2}\sqrt{m\ell},\qquad
        \rho_m=\tau r_m=O(K^4\sqrt{\ell/m}),
        \qquad g=M_{4B} y,\quad u=(I-M_{4B})y .
\]
选 \(C_r\) 大于 (992) 的常数。在固定 \(K_\pm,B\) 的主情形也可改用 \(r_m=m^{11/20}\)，此时以下含 \(\rho_m\) 的估计仍按 \(\rho_m=\tau r_m\) 读。取固定充分大的 \(C_*\)，考虑
\[
 \boxed{\begin{gathered}
       |x|\le r_m,\qquad \|y\|_8\le C_* \tau N^{1/8},\\
       \|g\|_4\le C_*\rho_m,\qquad
                            \mathcal M(u)\le C_*\epsilon .
 \end{gathered}}                                                    \tag{994}
\]
这些都是整个 \(y\in E\) 上的凸限制，且保持共同中心化子共轭不变。也可在第一行改限 \(P_Hy\) 的八次范数。事实上 \(\|P_L y\|_\infty\le C_a B\rho_m/m\)，由 (989) 得到，且
\(B\rho_m/(m\tau)=B r_m/m=O(K^5\sqrt{\ell/m})=o(1)\)
在 (991) 下成立，固定 \(K\) 的另一选择也有此性质。故两种八次球可相互放宽固定常数。

由 (992) 和 \(\|I-M_{4B}\|_{\infty\to\infty}\le C_a\)，原 (967) 的代表有 \(\mathcal M(u)\le C_a\epsilon,\ \|g\|_4\le C_a\sqrt B\,\epsilon\)。所以 (994) 覆盖同一好事件，\(C_*\) 可选到使代表严格在域内。这里 \(\rho_m\) 允许大于典型 \(g\) 的尺寸，为条件试变量的整个低球留有空间。高模积分的 \(P_L,P_H\) 仍是锐截断，平滑 \(M_{4B}\) 只是为了施加约束。

## 4　单射和行列式保留到四阶

在 (994) 上，\(\|y\|_4\le C_a K,\ \|y\|_\infty\le C_a K/\sqrt m\)。不需先证明 (974) 的锐低频上确界趋零。按 (976) 分解 \(L\)，对 \(u\) 的主线性项用 (993)，对 \(g\) 用四次 Sobolev，得
\[
       \|L(y)\|\le C_a(\rho_m+\epsilon+K^2/m)=o(1).                \tag{995}
\]
(976) 的余项使用 \(\|y\|_8^2+|b|\|y\|_4\le C_a K^2/m\)。归一 \(M_b\) 和其逆至多 \(C_a(1+K)\)，实际末列的固定秩差至多 \(C_a K/m\)，故 (977) 的相对误差为 \(O_a(K^2/m)\)。在 (983)–(984) 中，\(\|X\|_2+\|Z\|_2\le C_a(1+K)D_0\)，余项为 \(O_a(K^2/\sqrt m)D_0\)。用 (993) 和 \(g\) 的四次范数把 (985) 第一项系数换成 \(C_a(\epsilon+\rho_m)=o(1)\)，其余不动。于是同一图及全中心域仍单射，(990) 保留。

令 \(L_{\rm lin}(z)=\Lambda H_b U_{0,1}(z)\Lambda^{-1}\)，仅将 \(U\) 的一次项中 \(b\) 取零。实际五次及以上对数迹由 (995) 合计至多 \(C\|L(y)\|_{\mathfrak S_5}^5\)。按 (979) 证明的 Schatten 估计和 \(\|T\|_{\mathfrak S_5}^5\le\|T\|\|T\|_{\mathfrak S_4}^4\)，有
\[
 \begin{split}
       \|L_{\rm lin}(u)\|_{\mathfrak S_5}^5&\le C_a\epsilon\ell K^4,\\
       \|L_{\rm lin}(g)\|_{\mathfrak S_5}^5&\le C_a\ell\rho_m^5,\\
    \|L(y)-L_{\rm lin}(y)\|_{\mathfrak S_4}
                                     &\le C_a\ell^{1/4} K^2/m .
 \end{split}
\]
第三项的 \(\mathfrak S_5\) 范数不超过同一上端。这里分开处理 \(g\) 的必要性在于 (995) 的 \(\rho_m\) 可能远大于 \(\epsilon\)。四次迹改用**实际 \(b\)** 的一次齐次项时，差至多 \(C_a\ell K^5/m\)，用 \(\|y\|_8^2\) 作二次余量。一至三次迹及逐边 Haar 的局部 Taylor 余项按 (979) 至多 \(C_a\|y\|_\infty\|y\|_4^4\le C_a K^5/\sqrt m\)。因此
\[
 \begin{split}
   \left|\log|\det\widetilde M_b(y)|-\log|\det M_b(0)|
                                  -\sum_{j=2}^4J_{b,j}(y)\right|
   &\le C_a\left(
         K^5\ell^{3/2}/\sqrt m +\ell\rho_m^5+
                            (\ell^{1/4}K^2/m)^5\right)\\
   &=o(1).
 \end{split}                                                        \tag{996}
\]
右侧已吸收末列误差。该估计在限定域内逐场成立。高模作用、速度变换及低模积分的误差应分别估计。(996) 没有对这些量作统一的指数矩假设。
