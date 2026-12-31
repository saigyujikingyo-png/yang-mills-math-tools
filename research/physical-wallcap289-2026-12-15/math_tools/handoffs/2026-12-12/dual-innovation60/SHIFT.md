# 两个方向的真实三片比较

本页把相同 Wilson 热圆上的反射配对差写成可由加噪观测检验的量。前提是普通正转移、核的级联和正确的臂插入。转移不必可逆。非对跖布局时，两端点密度可相差很大。证明分别处理核相对比的小分母和正反三片律的重合。与 [CROSS](CROSS.md) 同一极限顺序。

## 1　少一格的两条臂

记 \(T\) 为除去最大本征值的一步转移，\(K_l=T^{l/a}\)，\(Z_R=\operatorname{Tr}K_R\)。以下长度为物理单位，所有真实读数按格对齐。\(U_i\) 为时带 \([0,b]\) 内的有界实规范不变读数，\(|U_i|\le1\)，支架在带内，\(B_i\) 为宽 \(b\) 的插入核，从近端向远端表示。故 \(|B_i|\le K_b\) 逐点，\(\|B_i\|_{\rm op}\le1\)。可使用乘积词 \(U_iU_h\)，对应核记 \(B_{ih}\)，不将其替换成核的乘积。\(i=1,\dots,M\) 为空间平移锚点。设
\[
 \sigma=-t,\qquad \ell_+=v-t-a,\qquad \ell_-=R-v+t,\qquad
 h^\pm=K_{\ell_\pm},\quad A^\pm_i=K_{r_\pm} B_i K_{\ell_\pm-r_\pm-b},\qquad
        r_+=\sigma,\quad r_-=c.
                                                               \tag{9}
\]
取 \(v\in[R/3,5R/12]\)，\(1\le s\le\sigma\le A\)，\(1\le c\le A\)，\(A+b<R/32\)。常用 \(A=O(\log R)\)。这里 \(A\) 与带插入 \(A_i^\pm\) 不同。端点对为 \(z=(x,y)\)，\(x\) 靠近读数，\(y\) 远离读数。两个臂都是从近端往外读，故用同一 \(B_i\)。在真实场上负臂使用 \(P=\theta_t\tau_{t+c}U\)，支架在 \([t-c-b,t-c]\)。取 \(c=\sigma\) 时就是 \(P=\theta_t U\)，取 \(c=1\) 则负臂一直靠近移动的近端。写
\[
 f=A^+/h^+,\quad p=A^-/h^-,\quad
 Q^\pm_{ih}=A^\pm_{ih}/h^\pm .
\]
各比值逐点读核。\(Q^\pm\) 是原词的条件二矩。无下标的 \(f,p\) 为 \(M\) 维向量。

\(T_x,T_y\) 分别在一端作一次原转移，另一端不动。对 \(d=x,y\) 定
\[
 d\omega_d=\frac{h^-(z_0) T_d(z_0,z_1) h^+(z_1)}{Z_R}\,dz_0\,dz_1 .
                                                               \tag{10}
\]
不动坐标只积分一次。因 \(T_x h^\pm=T_y h^\pm\)，两律在 \(z_0\) 的边缘相同，在 \(z_1\) 也相同。二者均为概率。读成实际时间，\(\omega_x\) 取 \(z_0=(X_t,X_v),z_1=(X_{t+a},X_v)\)，正臂为 \(\tau_aU\)。\(\omega_y\) 取 \(z_0=(X_t,X_v),z_1=(X_t,X_{v-a})\)，正臂为 \(U\)。记 \(Q_s\) 为每个锚点的原反射配对 \(E[(\theta_0U_i)\tau_s U_i]\)，不要与条件矩阵混用。于是
\[
   E_{\omega_x}p_0\cdot f_1=M Q_{\sigma+c+a},
   \qquad E_{\omega_y}p_0\cdot f_1=M Q_{\sigma+c}.                  \tag{11}
\]
这两式也可由 \(\sum_i\langle A^-_i,T_d A^+_i\rangle_{\rm HS}/Z_R\) 逐项核对。

## 2　仅在原格上非负即可

置 \(F_0=E_\omega[f_1\mid z_0],\ P_1=E_\omega[p_0\mid z_1]\)，并写
\[
        u=f_1-F_0,\qquad w=P_1-p_0 .
\]
对每个方向，每个单独坐标，及将 \(f,p\) 换作任意 \(Q^\pm_{ih}\) 的相应式，均有
\[
 \begin{split}
 \|F_0-f_0\|_{L^2(\omega)}+\|P_1-p_1\|_{L^2(\omega)}
         &\le C_R a,\\
 \|f_1-f_0\|_{L^2(\omega)}+\|p_1-p_0\|_{L^2(\omega)}
         &\le C_R\sqrt a .
 \end{split}                                                     \tag{12}
\]
这些是每个固定 \(R\) 下的上端。常数能依赖 \(R,S_R\)，不需对 \(R\) 一致。\(o_R(1)\) 表示先对这个固定 \(R\) 取充分细格时趋零。

**证明。** \(F_0=(T_d A^+)/(T_d h^+)\)。考虑一个坐标，令 \(H_0=h^+\)，\(B_0=A_i^+\)，\(H_1=T_d h^+\)，\(B_1=T_d A_i^+\)。将 \(T_d\) 改成 \(K_\lambda\) 给出一族 \(H(\lambda),B(\lambda)\)，\(\lambda\) 在零附近的固定小区间，含格点 0 和 \(a\)。负移位只从实际空隙的正传播时长中减去，不反演转移。每个格点有 \(H\pm B\ge0\)。对实数非格点不作该假设。

函数及前两阶导数绝对值之和在此区间上的上确界有一个包络 \(J(x,y)\)，\(\|J\|_{\rm HS}/\sqrt{Z_R}\le C_R\)。确切地，在加宽一点的区间上用一维 Sobolev 不等式，将点态上确界的平方积分换成至三阶导的核平方积分。对长空隙的一段保留至少 \(R/8\) 给 Hilbert–Schmidt 范数，余下导数用
\(\sup_{E\ge0} E^j e^{-\epsilon E}<\infty\)。若导数在短端，\(\min(\sigma,c)\ge1\) 留出固定正宽即可。带核只付算子范数。这给共同的 \(C_R\) 和几乎处处的实变量连续可微版本，包含所有被用到的有限个格点。

对 \(L=H\pm B\)，在 \(\lambda=a\) 选逆着导数符号的格步，长度 \(l\) 取为 \(\min(\epsilon,\sqrt{L(a)/J})\) 向上取整到格点，且至少为 \(a\)。这里 \(\epsilon\) 为固定小内半径，在 \(J=0\) 处直接略过。Taylor 及终点真实非负给
\[
   |L'(a)|\le L(a)/l+lJ/2\le C(\sqrt{H_1 J}+aJ).
\]
当最小值取到 \(\epsilon\)，用 \(L(a)\le2H_1\le2J\)。再用 Taylor 得
\[
       |B_1-B_0|+|H_1-H_0|\le C a(\sqrt{H_1 J}+aJ).
\]
若 \(H_1\ge a^2J\)，用
\(H_1|B_1/H_1-B_0/H_0|\le|B_1-B_0|+|H_1-H_0|\)；
否则用两个读数均有界。两种情形都给
\[
 H_1|B_1/H_1-B_0/H_0|^2\le C a^2 J .
\]
乘 \(h^-/Z_R\) 积分，Cauchy 给出 (12) 第一行的首项。另一端交换两臂，乘积读数也按同一规则处理。这一步不能只用核差的未加权二范数再直接除以 \(H_1\)。

最后，\(\|u_i\|^2=E f_{1,i}^2-E F_{0,i}^2\)。两边缘密度之差的 \(L^1\) 范数至多 \(C_R a\)，由 (10) 的两个长幂差与 Cauchy 得到。再用第一行和有界性得 \(\|u_i\|^2\le C_R a\)，同理对 \(w_i\)。三角不等式给第二行。

## 3　只在两个真实方向的重合部分换端

同一方向内交换 \(z_0,z_1\) 记作 \(\omega^{\rm rev}\)。令
\[
       \rho=\min(1,d\omega^{\rm rev}/d\omega),\quad
       h_d^2=\int(\sqrt{d\omega_d}-\sqrt{d\omega_d^{\rm rev}})^2,\quad
       J_d=E_{\omega_d} u^{\mathsf T}Q_0^- u,\quad
       W_d=E_{\omega_d}\rho\,u\cdot w .                       \tag{13}
\]
这里 \(h_d^2\) 未除以二。单步结论为
\[
 \boxed{\quad
 \left|2M(Q_{\sigma+c}-Q_{\sigma+c+a})-W_x+W_y\right|
      \le4\sum_{d=x,y} h_d\sqrt{J_d}+C_R a (h_x+h_y)+O_R(a^{3/2}).
       \quad}                                                 \tag{14}
\]
若将 (14) 的 \(J_d\) 换为
\(J_d^{\rm raw}=E_{\omega_d}(p_0\cdot(f_1-f_0))^2\)，可以删去 \(C_R a(h_x+h_y)\)。求和后两种同样适用。

确切地，由 (11) 及共同的首端边缘，两方向中只需相减 \(E_\omega p_0\cdot(f_1-f_0)\)。在 \(\rho\,d\omega\) 上作交换，其值恰为
\(-E_\omega\rho(p_1-p_0)\cdot(f_1-f_0)/2\)。用 (12) 换成 \(-W_d/2\)，误差至多 \(C_R a^{3/2}\)。在剩余正测度上，\(E_\omega(1-\rho)^2\le4h_d^2\)。Cauchy 给 \(2h_d\sqrt{J_d^{\rm raw}}\) 的上端，且
\(\sqrt{J_d^{\rm raw}}\le\sqrt{J_d}+C_Ra\)，因为 \(p_0p_0^{\mathsf T}\preceq Q_0^-\)。这就是 (14) 及所列附加项。若直接将整测度作交换，会把另一侧条件二矩换到错误端点。

取 \(\sigma\) 网格从 \(s+a\) 到 \(s+B\)，长度 \(B>0\) 固定或在每个固定 \(R\) 下有界；对 \(v\) 取上述区间全部格点的均匀平均。用 \(\mathcal S\) 表示先对 \(\sigma\) 求和、再对 \(v\) 平均，也可将起点改为 \(s\)。若 \(\mathcal S(h_x^2+h_y^2)=O_R(1)\)，则
\[
 \left|2M\mathcal S(Q_{\sigma+c}-Q_{\sigma+c+a})-
                      \mathcal S(W_x-W_y)\right|
   \le 4\sqrt{\mathcal S(h_x^2+h_y^2)\,
                      \mathcal S(J_x+J_y)}+o_R(1).                \tag{15}
\]
其中 \(a^{3/2}\) 项求和至多 \(C_R\sqrt a\)，附加项的和由 Cauchy 也至多 \(C_R\sqrt a\)。用[三片漂移费用](../innovations60/DRIFT.md)和[条件标签](../innovations60/LABEL.md)可独立支付各项。当 \(c=1\) 固定时，取首点 \(s+a\) 得主和恰为 \(Q_{s+1+a}-Q_{s+B+1+a}\)，同源热谱在固定正实距离处可一致地去掉偏移 \(a\)。若改用 \(c=\sigma\)，\(Q_s\) 关于真实距离凸，每个首半步的差不少于整步差的一半，首点会产生两格偏移。

**放在后验二矩上的换端。** 写 \(\widehat Q_0^+=E_{\omega_d}[Q_1^+\mid z_0]\)，它恰是给定首端的源条件二矩。为免误解，这个记号与上文 \(Q^+(z_0)\) 的差通常非零。由 (12) 有 \(\|\widehat Q_0^+-Q^+(z_0)\|_2\le C_R a\)。因此
\[
 E_\omega\rho^2 w^{\mathsf T}\widehat Q_0^+ w
       \le 2E_\omega w^{\mathsf T}Q_1^+ w+O_R(a^2).              \tag{15a}
\]
可以把 2 换为 \(1+o_R(1)\) 并留每步 \(o_R(a)\)。只求逐步 \(O_R(a^{3/2})\) 误差时，将一个增量用逐点上界支付即可。下述平方根估计还给出固定系数放宽后的 \(O_R(a^2)\) 误差。改在正二次型的平方根上估计，再用重合测度作一次交换。

用 \(\mathbb A\) 记由 \(A^+_{ih}\) 排成的矩阵核。对每个实向量 \(c\) 考虑 \(G=c^{\mathsf T}\mathbb A c\)，作与 §2 完全相同的单参数移动。逐格点 \(0\le G\le M\|c\|^2 H\)。在 \(J\) 中加入全部这些矩阵元的前三阶估计，仍可取 \(\|J\|_{\rm HS}\le C_R\sqrt {Z_R}\)。对长度端点 0 与 1（即 \(0,a\)）均可沿内邻域作 §2 的正函数估计，因而
\[
   |\sqrt{G_1}-\sqrt{G_0}|\le C_R a\|c\|\sqrt J.
\]
若两项的最大值小于 \(a^2\|c\|^2J\)，此式直接成立。否则将 \(|G_1-G_0|\) 的导数上端除以较大平方根。\(H\) 用相同的估计。对格点定义 \(R_j=G_j/H_j\)，便有
\[
 \sqrt{H_1}\,|\sqrt{R_1}-\sqrt{R_0}|
 \le |\sqrt{G_1}-\sqrt{G_0}|+\sqrt{R_0}\,|\sqrt{H_1}-\sqrt{H_0}|
 \le C_R a\|c\|\sqrt J .
\]
这些不等式在同一满测集上对所有 \(c\) 成立，有限矩阵包络和有理向量稠密性足够。取 \(c=w(z_0,z_1)\) 后用 \(\|w\|\le2\sqrt M\)，乘 \(h^-\) 并按 (10) 积分，所得平方根换比误差的 \(L^2(\omega)\) 范数至多 \(C_R a\)。

记 \(p_1-p_0=\delta p\)。按 \(\rho^2\le\rho\) 和刚证的估计，(15a) 左端开根后至多
\[
 \begin{split}
 \|\sqrt{Q^+(z_0)}\,\delta p\|_{L^2(\rho\omega)}+C_Ra
 &=\|\sqrt{Q^+(z_1)}\,\delta p\|_{L^2(\rho\omega)}+C_Ra\\
 &\le\|\sqrt{Q^+(z_1)}\,w\|_{L^2(\omega)}+C'_Ra .
 \end{split}
\]
两次换 \(w\leftrightarrow\delta p\) 用 (12) 和矩阵范数上端 \(M\)。中间等号才使用重合律的对称性。取 Young 参数一得到 (15a)，取 \(a^{1/4}\) 得系数 \(1+a^{1/4}\) 和逐步余项 \(O_R(a^{7/4})\)。即使有零特征值也成立。
