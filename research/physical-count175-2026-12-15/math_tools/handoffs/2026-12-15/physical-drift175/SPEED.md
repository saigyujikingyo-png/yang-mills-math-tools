# 不分档的两条线判据和原速度的频率表

ED103–116。沿 [ED76–102](LINES.md)。只要 \(N\gtrsim L^2\) 可直接用 ED85。若用 ED100，以下可取 \(N\gtrsim L^2\beta^{-3/2}\)。写
\[
 \ell_N=1-\Gamma_m^{(N+1)}+p_h(1)+\epsilon_N,
 \qquad \epsilon_N=
 \begin{cases}
 (1+m)e^{-cB},&\text{ED85},\\
 e^{-cV/\beta^{25}},&\text{ED100}.
 \end{cases}                                                     \tag{ED103}
\]
记 \(\nu\) 为 ED77 的 \(I_\gamma^2\) 改权并归一后的概率律，\(\overline y=\int_0^1y(t)\,dt\)，\(\operatorname{var}_t y=\int_0^1(y-\bar y)^2\)。以下曲线的统计量为
\[
 A(y)=r^2+\operatorname{var}_t y,\qquad
 C_a(y)=r^2+\mathscr E_{a r}(y),\qquad \theta_a(y)=C_a(y)/A(y).
 \tag{ED104}
\]
\(a>0\) 固定。注意 \(A\) 是轨道内的时间方差加常数，完全不读不同起点之间的偏差。

## 1　另一条线可单独选

第二份可取独立的任意流线 \(\zeta\)，从同一 \(\rho\) 起步，令 \(\tilde y=Y(\tilde X_t)\)。允许预先随机选流，若选择随机化，只需条件于选定的流后有相同的 ED78 前四项，绝对常数可放宽。具体要求是换元由 \(j_t\) 给出，\(-\partial_t\log j_t=q_t\) 一致有界，\(\dot{\tilde X}_t=\sqrt m\,\tilde W_t\)，且沿每条线 \(\int|\tilde W_t|^2\le C\)。另一套独立公平符号的 ZR4、同一套时长而不同的有界实读数、静止流均可用。第二份不参加读数，故不需 \(Q\) 下端或首步亏损。记其轨道律为 \(\lambda\)。则
\[
 \boxed{\quad
 E_{\gamma\sim\nu,\ \zeta\sim\lambda}
   \frac{A(\tilde y_\zeta)}{C_a(y_\gamma)+C_a(\tilde y_\zeta)}
                              \le C_a' \ell_N .
 \quad}                                                         \tag{ED105}
\]
同样可给定第一份符号 \(\sigma\) 后再选第二份流，要求换元及常数对所选流一致，第二份起点条件独立。此时在 ED105 中按条件律积分。

对任一曲线取 ED97 的最优 \(z\)，再加 \(\pm rt\)，选使时间方差较大的符号，仍写 \(z\)。因为两种方差均值是原值加 \(r^2/12\)，
\[
 \begin{gathered}
 \|z-y\|_\infty\le(a+1)r,\qquad
 \|\dot z\|_2^2\le2C_a(y),\\
 D_z^2:=\operatorname{var}_t z\ge r^2/12,\quad
              c_a A(y)\le D_z^2\le C_a' A(y).
 \end{gathered}                                                  \tag{ED106}
\]
末两个比较来自去掉常数的正交投影收缩和三角不等式。另有 \(D_z^2\le\|\dot z\|_2^2\) 由一维 Cauchy，故 \(\theta_a\) 有正下端。取第二份振幅
\[
 J_2(u)=\frac{1}{D_{z_2}}\int_0^u(\bar z_2-z_2(v))\,dv,\qquad
 \varphi_2=J_2/j_{2,u}.
 \tag{ED107}
\]
此时 \(J_2\) 两端为零，\(\|J_2'\|_2=1,\ \|J_2\|_\infty\le1,\ \int J_2\dot z_2=D_{z_2}\)。最后一个等式用一维分部。用 ED90–95，第一线仍取 \(\xi\)，这次不删任何线，取
\[
 \Lambda=\frac{I_1 D_{z_2}}{C_a(y_1)+C_a(y_2)} .
 \tag{ED108}
\]
ED95 末上端换成 \(C[C_a(y_1)+C_a(y_2)]\)。因此信号及其 Cauchy 第一因子的平方分别等于和至多常数倍的
\[
 E_{U,U',\lambda\mid\sigma}
            \frac{I_1^2 D_{z_2}^2}{C_a(y_1)+C_a(y_2)} .
 \tag{ED109}
\]
给定流的换元只用于已去掉 \(\Lambda\) 的第二个因子。取 ED84 下确界，平均 \(\sigma\)，用 ED78 归一和 ED86 即得 ED105。

## 2　定量的逆否

取独立的第二套 ZR4 公平符号，以有界的 \(\nu\) 对原律密度再乘一次，ED105 给两条独立 \(\nu\) 曲线的估计。对调两线相加得
\[
 \boxed{\quad
 E_{\nu\otimes\nu}\frac{A(y_1)+A(y_2)}{C_a(y_1)+C_a(y_2)}
                                \le C_a'\ell_N .
 \quad}                                                         \tag{ED110}
\]
其中被积函数至少为 \(1/\max(\theta_a(y_1),\theta_a(y_2))\)，所以对任意 \(R>0\) 有
\[
 \int_0^\infty \Pr_\nu\{\theta_a\le u\}^2\,\frac{du}{u^2}
           \le C_a'\ell_N,\qquad
 \Pr_\nu\{\theta_a\le R\}\le C_a'\sqrt{R\ell_N}.
 \tag{ED111}
\]
第一式用非负层析，第二式对 \(u\ge R\) 积分。由 ED79 可在第二式将 \(\nu\) 换为星号律，另加 \(O(p_h(1))\) 和固定倍常数，直接用 \( |I^{(a')}|^2\le 2|I|^2+2|I^{(a')}-I|^2 \) 即够。若有固定质量的轨道满足 \(C_a\lesssim A\)，ED111 直接排除亏损趋零。在 \(\mathscr R_K\) 上，\(\|z'\|_2\le Kd(y)\) 且 \(\operatorname{osc}z\ge\operatorname{osc}y-2Kr\)。由
\[
 (\operatorname{osc} z)^2\le
     8\|z-\bar z\|_2\|\dot z\|_2
 \tag{ED112}
\]
知 \(C_K(y)\le C'_K A(y)\)。确实从 \(z=\bar z\) 处积分 \((z-\bar z)^2\) 的导数，再用 \(\operatorname{osc}z\le2\|z-\bar z\|_\infty\)。若 \(\operatorname{osc}y\le4Kr\) 用 \(A(y)\ge r^2\) 即够。故 ED110 也包含 ED81，直接用 ED87–96 的证明只需同一组符号。

取静止流还有
\[
             E_\nu\frac{r^2}{r^2+C_a(y)}\le C_a'\ell_N .
 \tag{ED113}
\]
更一般若存在另一族允许流的 \(A(\tilde y)\ge b^2,\ C_a(\tilde y)\le K b^2\) 的质量至少 \(p>0\)，则任意预定 \(b=b(L)\) 都有
\[
                  \Pr_\nu\{C_a(y)\le K b^2\}
                           \le (2K/p) C_a'\ell_N .
 \tag{ED114}
\]
这里要求第二族与第一族独立或每个第一份符号均有这个条件下端。允许比较一种读数的实际漂移速度和另一种读数的可用行程。

## 3　完全用同一份的时间频率检验

令 \(y_j=\sqrt2\int_0^1 y(t)\cos(\pi j t)\,dt\)，\(j\ge1\)，并记 \(\alpha=\langle D(Y/\sqrt{M_0}),W\rangle\) 为 [SF16](../physical-shift174/CROSSING.md) 的零模速度，\(M_0=V/256\)。设 \(\alpha_j=\sqrt2\int_0^1\alpha(X_t)\sin(\pi jt)\,dt\)。一维分部给
\[
 \operatorname{var}_t y=\sum_{j\ge1}y_j^2
      =m M_0\sum_{j\ge1}\frac{\alpha_j^2}{\pi^2j^2},
 \qquad
 \mathscr E_{ar}(y)\le \int_0^1|\dot y|^2
                     =mM_0\sum_{j\ge1}\alpha_j^2 .
 \tag{ED115}
\]
因此在亏损趋零的支上，
\[
 \boxed{\quad
 \frac{1+(m/s)\sum_{j\ge1}\alpha_j^2}
      {1+(m/s)\sum_{j\ge1}\alpha_j^2/(\pi^2j^2)}
                    \to\infty\quad\text{依星号概率}.
 \quad}                                                         \tag{ED116}
\]
实际流线只用一份计算。特别每个固定 \(J\) 的前 \(J\) 个速度模平方和占总速度平方和的比例趋零，分母为零的线概率趋零。同时总速度平方和乘 \(m/s\) 必须发散。此处用时间频率，不是空间动量。带内平滑的 ED82 还可去掉许多微小高频扰动，例如在任意振幅的低频背景上叠加高度不超过 \(O(r)\) 的任意快扰动。若仅见原速度高频，尚不能反推 ED82。即使两式全满足，也只是删去一些反设分支。
