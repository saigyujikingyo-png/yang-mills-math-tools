# 半单常边三元组的离散钉端积分

设 \(\mathfrak k\) 是固定紧半单实李代数，用任一固定不变正定度量。按此度量给 \(\mathfrak k^3\) 取 Lebesgue 测度，
\[
 m=3\dim\mathfrak k,\qquad
 Q(u)=\tfrac12\sum_{i<j}|[u_i,u_j]|^2,\qquad
 H_{\mathfrak k}=-\tfrac12\Delta+Q,\qquad E_{\mathfrak k}=\inf\sigma H_{\mathfrak k}.
\]
若 \(\mathfrak k=0\)，规定能量为零，本文的积分为一。下面取 \(m>0\)。各简单理想两两正交，算子在其上作张量和。[第 71 轮 SPECTRUM §1](../small-valley71/SPECTRUM.md) 与 [AGMON §1](../small-valley71/AGMON.md) 给出严格正的单重归一基态 \(\varphi\)，以及
\(\varphi\in\mathcal S,\ \int e^{c|u|^{3/2}}|\varphi(u)|^2\,du<\infty\)。
这也可逐简单理想相乘得到。全局伴随不变空间中的谱底相同。

## 1　保留首尾钉点和全部归一

取 \(h\downarrow0,\ 1\le V\le L^3,\ L=h^{-o(1)}\)，并记
\[
 \kappa=(h^2/V)^{1/3},\qquad R=1+|\log h|,\qquad
 O_*(h^a)=O(P(L,R)h^a),
\]
\(P\) 为固定多项式，逐处可变。允许 \(n\ge1,\ nh=O_*(1)\)。在 \(w_0=w_n=0\) 之间设 \(u_j=\sqrt\kappa\, w_j\)，定义
\[
 Z_{\mathfrak k}=(2\pi)^{-mn/2}\!
    \int_{|u_1|,\ldots,|u_{n-1}|\le R}
    \exp\!\left(-\tfrac12\sum_{j=1}^n|\Delta w_j|^2
                     -\kappa\sum_{j=1}^{n-1} Q(u_j)\right)
                           \prod_{j=1}^{n-1}dw_j,\qquad
                   \Delta w_j=w_j-w_{j-1}.                            \tag{Q1}
\]
则对所有允许步数一致，
\[
 \boxed{\displaystyle -h\log Z_{\mathfrak k}
           =nh\,\kappa E_{\mathfrak k}+O_*(h).}                        \tag{Q2}
\]
在 (Q1) 归一化后的概率律下还成立
\[
 \sup_j |w_j|\le \kappa^{-1/2}R=O_*(h^{-1/3}),\qquad
 \sum_{j=1}^n\mathbb E|\Delta w_j|^2+
          4\kappa\sum_{j=1}^{n-1}\mathbb E Q(u_j)\le m(n-1).           \tag{Q3}
\]
后一式的证明只用伸缩。把所有内部球放大为原半径的 \(t\) 倍，积分随 \(t\) 非减。在积分内换回固定球，体积乘 \(t^{m(n-1)}\)，两种作用分别乘 \(t^2,t^4\)。在 \(t=1\) 求导即得 (Q3)。条件律在全程同时取负下不变。证明不以逐个坐标反号为对称性。

## 2　球内一步的上下端

在半径 \(R\) 的球 \(B_R\) 上，令
\[
 A_R=1_{B_R} e^{-\kappa Q/2} e^{\kappa\Delta/2}
                       e^{-\kappa Q/2}1_{B_R}
\]
按整个欧氏空间的热核压缩。它正半定且逐点非负。变量代换给出精确式
\[
               Z_{\mathfrak k}=\kappa^{m/2} A_R^n(0,0).               \tag{Q4}
\]
每步热核是协方差 \(\kappa I\)，有 \(n\) 个前因子，只有 \(n-1\) 个内部变量。

取球内单位向量 \(f\)，零延拓，设 \(g=e^{-\kappa Q/2}f,\ v=e^{\kappa\Delta/4}g\)。则 \(\langle f,A_R f\rangle=\|v\|^2\)，由 \(e^t-1\ge t\) 和 \(1-e^{-t}\ge t e^{-t}\) 分别给出
\[
 1-\|v\|^2\ge \kappa\langle g,Qg\rangle+\tfrac{\kappa}{2}\|\nabla v\|^2 .
\]
由热平均的 Jensen 不等式与四次多项式的有限展开，
\[
 |v|^2\le e^{\kappa\Delta/4}|g|^2,\qquad
 e^{\kappa\Delta/4}Q\le Q+C(\kappa |u|^2+\kappa^2).
\]
故右边至少 \(\kappa E_{\mathfrak k}\|v\|^2-C\kappa^2(R^2+\kappa)\)。这一步对任意 \(R>0\) 都有
\[
       (1+\kappa E_{\mathfrak k})\|A_R\|
                         \le 1+C\kappa^2(R^2+\kappa).                 \tag{Q5}
\]

反向只需取一只固定的测试族。用光滑 \(0\le\zeta\le1\)，支于半径 \(1/2\) 的球且在半径 \(1/4\) 内等于一。记 \(f_R=\zeta(\cdot/R)\varphi/\|\zeta(\cdot/R)\varphi\|\)。基态方程给
\[
 \langle f_R,H_{\mathfrak k} f_R\rangle
  = E_{\mathfrak k}+
       \frac{\|\varphi\nabla(\zeta(\cdot/R))\|^2}
            {2\|\zeta(\cdot/R)\varphi\|^2}
  \le E_{\mathfrak k}+C e^{-cR^{3/2}} .
\]
对 \(f=f_R\) 和上面的 \(g\)，由 \(1-e^{-t}\le t\) 与 Plancherel
\[
 1-\langle f_R,A_R f_R\rangle
       \le\kappa\langle f_R,Q f_R\rangle+\tfrac\kappa2\|\nabla g\|^2
       \le\kappa E_{\mathfrak k}+C\kappa^2 .                          \tag{Q6}
\]
最后用 \(\|\nabla g\|\le\|\nabla f_R\|+\tfrac\kappa2\|(\nabla Q)f_R\|\)，右侧两份范数一致有界，\(e^{-cR^{3/2}}\) 小于 \(h\) 的任意固定幂。此后仍取 \(R=1+|\log h|\)。

## 3　越过首尾的点值

当 \(n\ge2\)，由 \(\|A_R(0,\cdot)\|_2^2\le C\kappa^{-m/2}\) 及 (Q4)–(Q5)，
\[
 Z_{\mathfrak k}\le C\|A_R\|^{n-2}
     \le C\exp[-(n-2)\kappa E_{\mathfrak k}+C n\kappa^2(1+R^2)] .
\]
若 \(n=1\)，(Q1) 直接等于 \((2\pi)^{-m/2}\)。

为得下端令 \(k=\lceil1/\kappa\rceil\)。若 \(|u|\le R/2\)，
\[
       A_R^k(0,u)\ge c e^{-C R^4}\ge c' e^{-C R^4} f_R(u).             \tag{Q7}
\]
确实，在 \(k\) 步协方差 \(\kappa I\) 的自由桥上，总时间 \(k\kappa\in[1,2]\)，首尾自由密度至少 \(c e^{-C R^2}\)。各内点的均值在连接两端的线段上，协方差为 \(\kappa j(k-j)I/k\le I\)。联合界使出球概率至多 \(C k e^{-cR^2}=o(1)\)。留在球内的全势权至少 \(e^{-C k\kappa R^4}\)，且 \(\sup f_R\) 一致有界。最后一个与 \(f_R\) 比较的下界在整个 \(B_R\) 内有效。

若 \(n\ge2k\)，(Q4) 两端各用 (Q7)，对中间用谱 Jensen 得
\[
 \begin{split}
 Z_{\mathfrak k}
 &\ge c\kappa^{m/2}e^{-C R^4}
                    \langle f_R,A_R^{n-2k} f_R\rangle\\
 &\ge c\kappa^{m/2}e^{-C R^4}
                    \langle f_R,A_R f_R\rangle^{n-2k}
 \ge c\kappa^{m/2}e^{-C R^4-n\kappa E_{\mathfrak k}-C n\kappa^2}.
 \end{split}                                                       \tag{Q8}
\]
这里的 \(2k\) 步就在 \(n\) 步中，未另加时间。若 \(1\le n<2k\)，直接对从零到零的自由桥用同一球内估计，得
\(Z_{\mathfrak k}\ge c(2\pi n)^{-m/2}e^{-C R^4}\)，且此时 \(n\kappa=O(1)\)。
合并上端并用 \(h n\kappa^2(1+R^2)=O_*(h^{4/3})\) 即得 (Q2)。

(Q2) 只说明此固定有限维参考积分的代价。还须在真实电磁作用中出现 (Q1) 的同一四次项，才能将它用于原格。

