# 全边随动 Gaussian 试律与速度变差

用 [LOWER](LOWER.md) 的约定。允许任意时变平坦底表，旋度的秩可以改变。\(K\le P_*\)，其中 \(P_*\) 是 \(L,1+|\log h|\) 的任一预给固定多项式。在实矩阵嵌入中计速度变差，置
\[
 B=\|\dot\Gamma\|_\infty+\operatorname{Var}_{[0,\tau]}\dot\Gamma+K
\]
（导数的分布变差，若非 \(BV\) 则 \(B=\infty\)）。任取 \(h^{2/3}\le\delta\le1\)，令 \(b_\delta=C h\delta^{-1/2}\sqrt{N+1+|\log h|}\)，\(C\) 充分大。则
\[
 \boxed{\begin{split}
 -h\log\mathscr Y_n(\Gamma,b_\delta)
     &\le\mathcal A(\Gamma)+
             O_*\!\left(\delta+
             h^2\min\{K/\delta^3,\ B/\delta^2\}\right),\\
 -h\log Y_n(\zeta)
     &\le {\cal I}_\zeta(nh)+O_*(h^{2/3}).
 \end{split}}                                                      \tag{W4}
\]
第一行也对 (W2) 中给定 \(g=g_*\) 的积分成立。取 \(\delta=\sqrt h\) 可恢复任意 \(H^1\) 路的量级。取 \(\delta=h^{2/3}\)，第一行对 \(B\le P_*\) 给 \(O_*(h^{2/3})\)。由 [SPEED (1479)、(1484)](../small-shape81/SPEED.md) 和 [MINIMUM (1509)–(1511)](../small-shape81/MINIMUM.md)，每个保持分支取到一个有此界的实际极小路。在指数边上二阶求导只需再加各一阶速度的平方，积分由 \(2K\) 控制。因此第一行蕴含第二行，甚至对任意指定保持分支的极小路小管都可单独使用。较强的误差只涉及下端，未改变 [ACTION (A2)](../spatial-action81/ACTION.md) 的另一侧误差。

## 1　选每一层的协方差

写 \(k=n-1\)，端点 \(w_0=w_n=0\)。内部点 \(1\le j\le k\) 取 \(C_j=C_{\Gamma(jh)}\) 为 [BLOCK (B2)](../small-bridge76/BLOCK.md) 的实际面群积微分，\(Q_j=C_j^* C_j\)。在同一份全边正交坐标 \(\mathbb R^N\) 内置
\[
 \begin{split}
   \rho_j&=\delta+j^{-1}+(n-j)^{-1},\qquad
   D_j=\omega(Q_j+\rho_j^2 I),\\
   R_j&=e^{-D_j},\qquad
   A_j=(2\sinh D_j)^{-1/2},\qquad
   A_j^2(I-R_j^2)=R_j .
 \end{split}                                                       \tag{W5}
\]
\(D_j\) 是矩阵，\(D(\Gamma_j)\) 是标量势。由 \(\|C_j\|\le C\)，
\[
   cI\le A_j\le C\rho_j^{-1/2}I,\qquad
   \|A_1\|+\|A_k\|\le C .
\]
端部附加项压小两端附近的试律方差，费用
\(h\sum_j \rho_j\le \tau\delta+C h\log(2n)\)。

独立取标准实 Gaussian \(z_1,\ldots,z_k\in\mathbb R^N\)，设
\[
 w_1=A_1 z_1,\qquad
 w_{j+1}=A_{j+1}\big(R_j A_j^{-1}w_j+(I-R_j^2)^{1/2}z_{j+1}\big)
                  \qquad(1\le j<k).
                                                                    \tag{W6}
\]
逐次有 \(\mathbb E w_j w_j^*=A_j^2\)，\(\mathbb E w_{j+1}w_j^*=A_{j+1}R_jA_j\)。线性变换 \(z\mapsto w\) 的 Jacobian 由三角形结构和 (W5) 精确给出
\[
 \det A_1 \prod_{j<k}\det A_{j+1}\det(I-R_j^2)^{1/2}
       = \det A_k\,\exp\Big(-\tfrac12\sum_{1\le j<k}
                                      \operatorname{Tr}D_j\Big).
                                                                    \tag{W7}
\]
这里及以下 \(j<k\) 的内部和均从 \(1\) 起算。无需让不同时刻的矩阵交换。

## 2　动能的一次变化只付端点

记 \(\Delta A_j=A_{j+1}-A_j\)，\(\|\cdot\|_2\) 为 Hilbert–Schmidt 范数。由 (W6)，
\[
 \begin{split}
 \mathbb E|w_{j+1}-w_j|^2
    &=\|\Delta A_j\|_2^2+2\operatorname{Tr}(A_j^2(I-R_j))
                         +2\operatorname{Tr}(\Delta A_j A_j(I-R_j)),\\
 A_j^2\big(2(I-R_j)+Q_j+\rho_j^2I\big)&=I .
 \end{split}                                                       \tag{W8}
\]
标量上 \(a=(2\sinh d)^{-1/2}, r=e^{-d}\) 满足 \(r^{-1}-r=a^{-2}\)。
令 \(G'(a)=a(1-r(a))\)。则 \(|G''(a)|\le C\) 对 \(a\ge c\) 成立，因为 \(ar'(a)=2a^{-2}/(1+r^{-2})\)。任取自伴 \(A,A'\ge cI\)，在两者的正交本征基间用重叠模平方作权，将标量 Taylor 余项求和得
\[
 \left|\operatorname{Tr}\big((A'-A)G'(A)\big)
       -\operatorname{Tr}\big(G(A')-G(A)\big)\right|
       \le C\|A'-A\|_2^2 .
\]
因此 (W8) 末迹求和的上端只需 \(CN+C\sum_{j<k}\|\Delta A_j\|_2^2\)。首末两个电步和第 \(k\) 个磁价也各只有 \(O(N)\) 的平均费用。令
\[
 L_2(w)=\tfrac12\sum_{j=1}^n |w_j-w_{j-1}|^2
             +\tfrac12\sum_{j=1}^k |C_jw_j|^2,\qquad
 \mathcal V=h\sum_{j<k}\|\Delta A_j\|_2^2.
\]
舍去 \(\rho_j^2\) 的正贡献后
\[
              h\mathbb E L_2(w)
                  \le hkN/2+C(hN+\mathcal V).
                                                                    \tag{W9}
\]
后面 \(hkN/2\) 将与 (W6) 中独立增量的对数密度相消。

## 3　允许零频率相遇的变差上端

在全边与全部实面矩阵空间的直和上置
\[
 H(t)=\begin{pmatrix}0&C_{\Gamma(t)}^*\\C_{\Gamma(t)}&0\end{pmatrix},
 \quad H_j=H(jh),\quad
 f_\rho(x)=\big(2\sqrt{x^2+\rho^2}\sqrt{1+(x^2+\rho^2)/4}\big)^{-1/2}.
\]
总维数至多 \(CN\)，\(f_{\rho_j}(H_j)\) 的边块正好为 \(A_j\)。下式只用标量差商及两组基的重叠模平方
\[
 \boxed{\quad
  \mathcal V\le C hN\log(2n)
         + C h^2\min\{ K/\delta^3,\ \sqrt N\,B/\delta^2\}.
 \quad}                                                            \tag{W10}
\]
先分开 \(\rho\) 与 \(H\) 的变化。对 \(0<\rho\le3\)，有
\(|\partial_\rho f_\rho(x)|\le C\rho^{-3/2}\)。因此只变 \(\rho\) 的平方差和至多
\[
 CN\sum_{j<k}\frac{|\rho_{j+1}-\rho_j|^2}
                        {\min(\rho_j,\rho_{j+1})^3}
       \le CN\log(2n).
\]
确实，第 \(j\) 次差的绝对值至多 \(1/(j(j+1))+1/((n-j-1)(n-j))\)，分母中的最小值同时至少为 \(1/(j+1)\) 和 \(1/(n-j)\)。

固定 \(\rho\ge\delta\) 时令 \(\theta(x)=\arctan(x/\delta)\)。有
\[
  |f_\rho'(x)|^2\le C(x^2+\rho^2)^{-3/2}
          \le C\delta^{-2}\theta'(x).
\]
对两个实数 \(x,y\) 积分并用 Cauchy，再用两组本征基间的模平方重叠权得到
\[
 \|f_\rho(H')-f_\rho(H)\|_2^2
   \le C\delta^{-2}
          \operatorname{Tr}\big((H'-H)(\theta(H')-\theta(H))\big)
   \le C\delta^{-3}\|H'-H\|_2^2 .                                  \tag{W11}
\]
每面仅含四边，所有边归属有界个面，因而 \(\|\dot H\|_2\le C|\dot\Gamma|\) 几乎处处。将最后一项相加并乘 \(h\) 得 (W10) 的第一选择。

若 \(\dot\Gamma\) 有界变差，则
\[
 \|\dot H\|_{\infty,2}+\operatorname{Var}_2\dot H\le C B.
\]
这是在面乘积上用一次微分的变差公式。二阶项逐面有界于该面各边速度平方之和，用有界重叠及 \(\int|\dot\Gamma|^2=2K\) 即可。对 (W11) 的中项记 \(u_j=H_{j+1}-H_j\)，\(\Theta_j=\theta(H_j)\)，则
\[
 \begin{split}
 \sum_{j<k}\operatorname{Tr}\big(u_j(\Theta_{j+1}-\Theta_j)\big)
   &=\operatorname{Tr}\big(u_{k-1}\Theta_k-u_1\Theta_1
                  +\sum_{j=2}^{k-1}(u_{j-1}-u_j)\Theta_j\big)\\
   &\le C\sqrt N\,h B .
 \end{split}
\]
这里 \(\|\Theta_j\|_2\le C\sqrt N\)，且将相邻差写为 \(\dot H\) 相邻两段积分之差，得
\(\sum_{j=2}^{k-1}\|u_{j-1}-u_j\|_2\le h\operatorname{Var}_2\dot H\)。
这就证明 (W10) 的第二选择。整个计算不需要逐时刻按重数连续排列本征向量。

## 4　实际电磁价的平均费用

固定 [LOWER §1](LOWER.md) 的两个端点。令 \(G_0=X_0,\ G_n=X_n\)，内部 \(G_j=\Gamma(jh)\)，
\(X_j=\exp(h w_j)G_j\)。将 (W6) 条件在
\[
             \mathcal H=\{\max_{1\le j\le k}|w_j|\le b_\delta/h\}
\]
上，期望记为 \(\mathbb E_*\)。由 \(A_j^2\le C\delta^{-1}I\) 的 Gaussian 指数矩及并集，选 \(b_\delta\) 的前因子足够大即有
\(\mathbb P(\mathcal H^c)\le h^{12}\)。例如单时刻概率上端为 \(2^{N/2}\exp(-c\delta b_\delta^2/h^2)\)。事件在全体反号下不变。非负矩因条件化至多乘 \(1+O(h^{12})\)，特别由 (W9)–(W10) 和 \(\delta\ge h^{2/3}\) 得
\[
 h\sum_{j=1}^n\mathbb E_*|w_j-w_{j-1}|^2=O_*(1),\qquad
 \sup_j\mathbb E_*|w_j|^2\le CN/\delta,\qquad
 \sup_{j,e}\mathbb E_*|w_{j,e}|^4\le C/\delta^2.
\]
最后一个估计只需每边的固定维数。另一方面 \(\sum_{j=1}^k|z_j|^2\) 的二阶矩为 \(kN(kN+2)\)，故 Cauchy 给
\[
 h\mathbb E_*\!\left[L_2(w)-\tfrac12\sum_{j=1}^k|z_j|^2\right]
                          \le C\mathcal V+O_*(h).
                                                                    \tag{W12}
\]

电价用 \(U_j=\exp(h w_j)\)。按边有恒等式
\[
 |X_j-X_{j-1}|^2
   =|G_j-G_{j-1}|^2+|U_j-U_{j-1}|^2
     +2\langle G_j-G_{j-1},(I-U_j^* U_{j-1})G_{j-1}\rangle .
\]
第二项至多 \(h^2|w_j-w_{j-1}|^2\)。末项要保留一个速度差。对反 Hermitian \(u,v\)，
\[
 I-e^{-hu}e^{hv}
    = h\int_0^1 e^{-thu}(u-v)e^{thv}\,dt
    =h(u-v)+O\big(h^2|u-v|(|u|+|v|)\big).
\]
线性项期望为零，故乘 \(1/(2h)\) 后末项总和的期望绝对值至多
\[
 C h
  \left(\sum_j |G_j-G_{j-1}|^2\right)^{1/2}
  \left(\sum_j\mathbb E_* |w_j-w_{j-1}|^2\right)^{1/2}
            \sup_j(\mathbb E_*|w_j|^2)^{1/2}
                 =O_*(h/\sqrt\delta).
\]
第一项总共至多付 \(K+O_*(h^{3/2})\)，已计 \(R\le C h^2\sqrt V\)。

两端磁价按速率计为 \(O(R^2/h)\)。内部用 [BLOCK §3](../small-bridge76/BLOCK.md) 的逐面 Taylor 展开
\[
 \frac{S(X_j)}{h^2}
   =\tfrac12|C_jw_j|^2+hP_{3,j}(w_j)
                          +O\Big(h^2\sum_e|w_{j,e}|^4\Big).
\]
三次齐次项的条件均值为零，其余高阶项乘 \(h\) 求和为 \(O_*(h^2/\delta^2)\)。
令 \(L_{\rm true}=h^{-2}\sum_{j=1}^n[E(X_j,X_{j-1})+(S(X_j)+S(X_{j-1}))/2]\)。合并得
\[
  h\mathbb E_*[L_{\rm true}-L_2]
          \le K+O_*(h/\sqrt\delta+h^2/\delta^2)
          \le K+O_*(\delta).
                                                                    \tag{W13}
\]

## 5　积分常数、真实首值与结论

在固定两端的 \(n\) 步积分中仅保留上述管。设 \(d=\dim G\)。由 [TRANSFER (1006)](../small-flat71/TRANSFER.md)，
\[
 z_\beta^{-3Vn}\prod_{j=1}^k dX_j
   \ \ge\
  (j_G h^d)^{-3V}(2\pi)^{-nN/2}
     \exp\!\left(-C h^2\left(nN+\sum_{j=1}^k|w_j|^2\right)\right)
        \prod_{j=1}^k dw_j .
\]
前面的 \((j_G h^d)^{-3V}\ge1\) 可去掉。换成 (W6) 的 \(z\) 后再换成条件概率，除 (W7) 外得到
\[
      (2\pi)^{-N/2}\mathbb P(\mathcal H)
                    \exp\Big(\tfrac12\sum_{j=1}^k|z_j|^2\Big).
\]
由于 \(\det A_k\ge c^N\)，首末层所有未消去的常数在 \(-h\log\) 中至多 \(O_*(h)\)。Haar 和电归一的平均对数误差乘 \(h\) 后至多 \(O_*(h^2/\delta)\)。

令 \(J(X_0,X_n)\) 为固定两端保留此管的 \(n\) 步积分，含 \(\lambda_0^{-n}\)。对条件概率用 Jensen，代入 (W12)–(W13)，得到
\[
   -h\log J(X_0,X_n)
        \le K+\tfrac h2\sum_{j<k}\operatorname{Tr}D_j
                     +\tau\log\lambda_0+C\mathcal V+O_*(\delta).
\]
由 (W5)，\(\omega(u+\rho^2)-\omega(u)\le\rho\)，故
\[
 \begin{split}
 \tfrac h2\sum_{j<k}\operatorname{Tr}D_j+\tau\log\lambda_0
    &\le h\sum_{j=0}^{n-1} D(\Gamma_j)
            +\tau\log(\lambda_0 e^{F_0})+C hN\sum_{j=1}^k\rho_j\\
    &\le \int_0^\tau D(\Gamma(t))\,dt + O_*(\delta).
 \end{split}
\]
第一步把缺少的两份非负总频率补在右侧并用 [BLOCK (B2)](../small-bridge76/BLOCK.md)，第二步用弦长 Lipschitz 估计以及 [GAP (1035)](../small-flat71/GAP.md)。代入 (W10)，恢复 [LOWER §1](LOWER.md) 的两份端点球，即得 (W4)。

三处费用可由同一尺度核对。零频率正则化付 \(O_*(\delta)\)，四次磁余项付 \(O_*(h^2/\delta^2)\)，真实电步交叉项付 \(O_*(h/\sqrt\delta)\)。在 \(\delta=h^{2/3}\) 三项同阶。本页未由这份估计推断 \(h^{2/3}\) 项的系数。
