# 闭合平移差的任意负幂上端

沿用 [HEALTH_PLUS (E1)](HEALTH_PLUS.md)、[LONG_PLUS (G1)](LONG_PLUS.md) 的格权和记号，包括原行与直接 Wilson。把两个区间合在一起，取固定 \(0<a<1/6\)，适当增大一次固定的 \(B\)，则
\[
 n\Gamma^B\le T,\quad \tau=T/(n\beta^{1/3})\le C\beta^a
 \quad\Longrightarrow\quad
 \sup_b\frac{ e^{-TB_{n,\beta}}|Z_{T,b}-Z_{T,0}|}
                 {\operatorname{Tr}e^{-\tau{\bf H}}}
          =O_N(\beta^{-N})\quad\text{对每个固定 }N.              \tag{P1}
\]
右端对所有整格平移一致，两个积分可各自有 (H4) 允许的不同截断。这里没有把两份近似矩阵热迹的 \(o(1)\) 相减。消去平移依赖时必须保留精确的格上慢作用和快高斯积分。

## 1　使用共同的慢变量域

记 \(\epsilon_\infty\) 为小于任意固定 \(\beta^{-N}\) 的量。由 [HEALTH_PLUS §2–4](HEALTH_PLUS.md) 或 [LONG_PLUS §1、§5](LONG_PLUS.md)，在 (P1) 的归一下，删行尾及去健康域截断只付 \(\epsilon_\infty\)。同样可在中心图上只留两份补证中的慢变量好事件。短时可在格点之间附加自由条件桥，保持 (E4) 等好事件。长时取所有段都好。这些事件仅由 \(w,k\) 及附加桥决定，在各 \(b\) 上相同。慢变量换元保留精确 \(m(U)\) 的行列式。常值作用 \(\|R_0(x)\|^2\) 也逐字保留。二者只读 \(k\) 的伴随扭转，不读 \(b\)。在每个好域上有
\[
              \beta\|R_0(x)\|^2\le T\mathcal P,\qquad
              \|x\|_\infty=o(1/\mathcal P_0),
\]
其中 \(\mathcal P_0\) 是保证中心图可用所需的固定多项式。短时使用 (E8)，长时使用 (G6) 的无坏段情形。特别所有条件快高斯都在共同可逆区内。

下文固定 \(f,x,k\)。在 (S1)、(S2) 坐标中取 \(u=\sqrt\beta\,v\)，\(v=(z,A)\)，每时刻在同一个实欧氏子空间 \(\mathcal E\) 上。用 \(P_c\) 表示空间平移 \(y\mapsto y+c\) 作用在 \(\mathcal E\) 上的正交变换。记 \(O=\operatorname{Ad}k\)。只在本页写
\[
 R_b(v)=R(x,v),\quad L_b=\partial_v R_b(0),\quad A_b=L_b^*L_b,
       \qquad u_{j+T}=O P_b u_j .
\]
全场 Haar 的精确余因子记为 \(J(x,v)\)。这是 (S3) 的指数余项取指数，保留真实值。它是逐片因子的积，独立于 \(b\)。确实按 (R2) 先换空间片再换时间边，后者对相邻片点规变的微分落在三角阵的非对角块。空间有限元在右平凡化微分中只通过其恒等的伴随作用出现。时间 \(k_j\) 的左指数坐标也使时间 Jacobian 不读 \(k_j\)。每片的因子在同时平移其 \(z,A\) 时不变，因为平移只置换点和边，并保均值零、散度零及水平子空间。

令
\[
 \begin{split}
 F_b(u)={}&\log J(x,\epsilon u)-\log J(x,0)\\
 &-\frac\beta2\big[\|R_b(\epsilon u)\|^2-\|R_0(x)\|^2
                           -\epsilon^2\langle u,A_bu\rangle\big],
       \qquad \epsilon=\beta^{-1/2}.
 \end{split}                                                    \tag{P2}
\]
此式中的 \(R_0(x)\) 始终表示 (S4) 的空间常值背景值。保留一个共同快球 \(\|u\|_\infty\le K_0\)，取 \(K_0=\mathcal P\) 足够大，条件快高斯 \(\nu_b={\cal N}(0,A_b^{-1})\) 的球外概率为 \(\epsilon_\infty\)。在整球内有
\[
                     |F_b(u)|\le \mathcal P T\epsilon
                              \le \beta^{-1/6+a+o(1)}.             \tag{P3}
\]
能量部分由 \(\langle R_0(x),L_bv\rangle=0\)、二阶余项 \(\mathcal P\|v\|_\infty\|v\|_2\)、\(\beta\|R_0(x)\|^2\le T\mathcal P\) 直接展开。这里不要求整球满足 (F2)。Haar 部分保留 \(\log J(x,0)\) 后用每片对 \(v\) 的有界一阶导数即可。

快好事件还包括依赖 \(b\) 的直接面线性高斯界。去掉该界、只留整球时，补入的积分因 (P3) 及直接面高斯尾仍为 \(\epsilon_\infty\) 的条件相对量。故除去与 \(b\) 无关的共同因子，剩下的条件积分是
\[
       (\det A_b)^{-1/2}
       \int_{\|u\|_\infty\le K_0} e^{F_b(u)}\,d\nu_b(u)              \tag{P4}
\]
加上述可忽略的相对误差。积分因子本身为 \(1+o(1)\)。不把这一 \(o(1)\) 当成 (P1) 的精度。

## 2　搬移空间缝，保持颜色缝

每条时间局部项的定义域可先放在时间覆盖线上，跨度 \(O(W+1)\)。在这一段对所有 \(u_j\) 同作 \(P_c\)，各行的空间起点求和不变。直接面平方、每行平方、\(\|L_bu\|^2\) 的各时间层及 Haar 对数都有此性质。有限扭转 \(f_i(y)\) 在面环积中消去，在搬运字中对伴随作用恒等，所以不破坏同时平移。这个陈述逐项适用于所有固定阶 Taylor 系数。\(x_j\) 在空间常值，不随此次变换改变。

给 \(1\le r<T\) 取正交变换
\[
 (D_r u)_j=
 \begin{cases}
     u_j,&0\le j<r,\\
     P_{-b}u_j,&r\le j<T .
 \end{cases}
\]
对于原先在 \(T-1\) 与 \(0\) 间跨缝的段，\(P_{-b} O P_b=O\)。所以 \(D_r\) 只把空间平移缝移到 \(r-1\) 与 \(r\) 之间，原处仍用颜色扭转 \(O\)。精确地说，局部项在改用 \(D_r u\) 后与 \(b=0\) 的项相同，除非其时间支集遇到新缝。故
\[
 D_r A_b D_r^* \ \text{与}\ A_{b=0}
\]
均为同一循环带宽 \(w_0=C(W+1)\) 的对称阵，仅在新缝的 \(Cw_0\) 邻域内可能不同。这里要求的是完整的行首空间求和，对固定某个起点的单槽并不成立。

由 (S4)，一致有 \(\mathcal P^{-1} I\preceq A_b\preceq cI,\ c\le\mathcal P\)，\(c\) 可取相同。置 \(B_b=I-A_b/c\)，令
\[
 \Sigma_b^{(M)}=\frac1c\sum_{\ell=0}^M B_b^\ell,\qquad
 H_b^{(M)}=(\dim A_b)\log c-\sum_{\ell=1}^M
                                      \frac{\operatorname{Tr} B_b^\ell}{\ell}.
\]
取 \(M\ge Cc\sup_b\|A_b^{-1}\|(\log\beta)^2\) 的固定多项式上端。这两式分别以算子范数误差 \(\epsilon_\infty\) 逼近 \(A_b^{-1}\)，以绝对误差 \(\epsilon_\infty\) 逼近 \(\log\det A_b\)。第二式的维数因子 \(O(TS)\) 为固定多项式，已被指数截尾支付。取 (P1) 的 \(B\) 足够大，使 \(M w_0=o(T)\)。

对于每个时间对角块，另选一个距它 \(>(M+C)w_0\) 的 \(r\)。在这一块上，
\(D_r B_b^\ell D_r^*\) 与 \(B_{b=0}^\ell\) 在 \(0\le\ell\le M\) 时相同，因乘积路径走不到新缝。共轭保持该对角块的迹。因此
\[
                    \log\det A_b-\log\det A_{b=0}
                               =O(\epsilon_\infty).               \tag{P5}
\]
同理，给定任意**固定个数**的时间局部项支集，可选同一个 \(r\) 到所有这些支集的距离都大于 \((M+C)w_0\)。在这些支集的并上，\(D_r\Sigma_b^{(M)}D_r^*\) 与 \(\Sigma_{b=0}^{(M)}\) 的压缩整个相同，包括不同支集之间的块。

## 3　固定阶展开后逐个乘积消缝

给任意所求幂 \(N\)。将 (P2) 中每个局部项在 \(u=0\) 按 \(\epsilon u\) 展至充分大的固定阶 \(p\)，得
\(\sum_{j=0}^{T-1}P_{j,b}(u)\)。在快球上，全体余项至多
\(C_p\mathcal P_p\beta T\epsilon^{p+1}\)，这里 \(\mathcal P_p\) 是依赖固定阶的 \(\Gamma\) 多项式。指数、乘法和颜色投影的导数有界，行槽用固定阶字长矩估计，Haar 的对数导数由微分逆阵及维数给出。局部变量数至多 \(C S(W+1)\)，故固定阶系数绝对和也只有固定多项式损失。选 \(p\) 使该余项 \(O(\beta^{-N-2})\)。再按 (P3) 展外层指数至固定阶 \(m\)，使
\[
       (m+1)(1/6-a)>N+2 .
\]
这样 (P4) 里的积分可改成
\[
      \sum_{q=0}^m\frac1{q!}
      \sum_{j_1,\ldots,j_q}
          \mathbb E_{\nu_b}\prod_{\alpha=1}^q P_{j_\alpha,b}(u)
                 +O_N(\beta^{-N-1}).                              \tag{P6}
\]
在逐个多项式期望上已放开快球。理由是系数绝对和、项数 \(T^m\)、固定阶高斯矩都只有 \(\beta\) 的固定幂上端，球外概率及其平方根为 \(\epsilon_\infty\)。此处只对 (P3) 中的小和取指数 Taylor，若把每个未消去的动能项分别当成小量，(P6) 不会成立。

对每个多项式乘积，用 Wick 配对将真实协方差换成 \(\Sigma_b^{(M)}\)，总费用为 \(\epsilon_\infty\)，因为积的次数已固定。也可注意 \(\Sigma_b^{(M)}\) 自身正定。每项至多涉及 \(m\) 段短窗口，按 §2 选一个共同 \(r\)。用 \(D_r\) 改变变量后，乘积的全部局部项和所需协方差压缩都同 \(b=0\) 精确一致。因此 (P6) 的每个近似期望与 \(b=0\) 的相同。\(m\) 虽随所求精度改变，但对每次极限固定，\(M w_0=o(T)\) 的要求不随 \(m\) 增强。

合并 (P5)、(P6)，在每个共同慢场、\(k,f\) 上，(P4) 与 \(b=0\) 的条件积分比为 \(1+O_N(\beta^{-N})\)。其余共同底和共同因子非负。用 (E1) 或 (G1) 控制总质量，只需固定倍数上端。补回 §1 删失的相对 \(\epsilon_\infty\)，得 (P1)。

## 4　直接 Wilson 的非零动量下端

在未截断直接 Wilson 情形，记 \(Q=\mathscr T/\|\mathscr T\|\)，\(P_{\bf0}\) 为全部整格平移的平均，即零空间动量投影。取 \(T=\lceil n\Gamma^B\rceil\)。此时 \(\tau\to0\)，由 [HOT (T1)、(T9)](../physical-matrixwell105/HOT.md) 或 (E3) 的连续版，\(\operatorname{Tr} e^{-\tau{\bf H}}\le\beta^{O(1)}\)。[LIMIT §4](../physical-matrixwell105/LIMIT.md) 给 \(\|e^{-B_{n,\beta}}\mathscr T\|^{-T}=e^{O(\tau)}\)。故 (P1) 平均后给
\[
                 \operatorname{Tr}[(I-P_{\bf0})Q^T]
                                      =\epsilon_\infty .
\]
由于这是非负谱的和，所有非零空间动量的有限缩放能量
\(E=-\delta^{-1}\log\lambda(Q)\) 均满足
\[
          \inf_{p\ne0} E\,\frac{\Gamma^B}{\beta^{1/3}\log\beta}
                   \longrightarrow+\infty .                      \tag{P7}
\]
没有这类有限能量时下确界取 \(+\infty\)。这只给出了低能窗的排除，没有给出非零动量的精确色散关系。对带行平方的辅助权，仅有平移依赖的积分结论 (P1)。任意额外 \(e^{\pm o(1)}\) 的未知权都必须另算平移误差，不能自动继承任意负幂精度。
