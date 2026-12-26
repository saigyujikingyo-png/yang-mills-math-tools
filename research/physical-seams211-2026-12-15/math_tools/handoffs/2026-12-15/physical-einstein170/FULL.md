# 把筛掉的列放回同一张表

2026-12-17，EZ74–77。接[多带表 EZ64–73](VOTE.md)。以下不改任何好列的速率。只将先前未使用的原号放回，故补号总质量能降到 \(O(1/X)\)，且可在**全部原坐标**上记录加权结论。这是 [CF2](../physical-clock160/README.md) 以 \(1/X\) 计费的版本；未把 \(1/X\) 偷换成可能更小的实际原错号率。

## 1　误差较大的列用自己的截断

取 EZ64 的十五带，或 EZ72 任一预定 \(m\)，用同样的 \(e_j\) 覆盖所有 \(1\le j\le M\)。置
\[
 \begin{aligned}
 t_j&=X e_j,\quad X^{-1}\le t_j\le C,\quad\sum_j t_j\le C,\\
 \epsilon_j&=\min(1/4,\max(X^{-1/16},t_j^{1/8})),\qquad
 l_j=\log(1+\epsilon_j^{-1})\asymp 1+\log_+(1/t_j),\\
 \gamma_j&=\min(1,\max(X^{-\sigma},t_j^{2\sigma})),\qquad
 \widehat\Delta_j=P_j^{\rm mid}+e_j\gamma_j .
 \end{aligned}\tag{EZ74}
\]
用 \(\epsilon_j,l_j\) 代 EZ2 的 \(\epsilon,l\)，各列各自执行 EZ4，取相同的小 \(\eta\)。所有常数一致，因为 \(l_j\ge\log5\)，EZ3、EZ10 及 EZ15 都只用这个下端或保留显式的 \(l_j^{-1}\)。在 \(\mathcal J\) 上 \(\epsilon_j=X^{-1/16},\ \gamma_j=X^{-\sigma}\)，恰为上文原式。

仍记 \(r_*=2a_0-1\)，\(\sigma=7r_*/32-1/2>0\)。对 \(r_*\) 份不同带的平方误差乘积，真迹上端为
\[
 \frac C X(X e_j/\epsilon_j)^{r_*/2}
   =C e_j t_j^{r_*/2-1}\epsilon_j^{-r_*/2}
   \le C' e_j\gamma_j .
 \tag{EZ75}
\]
确实 \(t_j\le X^{-1/2}\) 时为 EZ72。中段用 \(r_*/2-1-r_*/16=2\sigma\)，上段用 \(4^{-8}\le t_j\le C\)。没有对全表共用最坏的 \(\epsilon_j\)。

不同列的 \(a_j\) 不相同，但平分界上每个 \(a_j(p)\le p\)，所以两列 \(u_{hj}+u_{hj'}\le1+2\eta\) 仍成立。EZ68–70 的误判项一律按 EZ75 收，优化与互斥合成对全体列成立。再按 EZ73 换形时，各列分别用 \(A=\widehat\Delta_j/L^2,\ B=A/l_j\)。所有列共用几何、条件核、平滑时间及平移平均。EZ30 按 \(\widehat\Delta_j\ge X^{-2-\sigma},\,l_j\le C\log X\) 统一取值。

## 2　全部原号的费用和信息

用 \(q=0\) 表示不作局部换形，或取 [EZ50](GROW.md) 的二幂 \(1\le q\le c_0\beta^{1/4}\)。仅最后一处用 \(w_0\) 表示补号。每列 \(j=1,\ldots,M\) 均有
\[
 \boxed{\begin{aligned}
 &E_\rho\big|\sqrt{w_j}-{\bf1}_{A=j}\big|^2
    +\rho(S_j\setminus G_j)+\rho(\{A=j\}\setminus G_j)\le C e_j,\\
 &\|{\cal D}\sqrt{w_j}\|^2\le
                   C\widehat\Delta_j/(L^2 l_j),\qquad
   \operatorname{osc}_D w_j^p\le C_p(R+q)/L,\\
 &d_D(w_j)+\|Q_D\sqrt{w_j}\|^2\le
 C\widehat\Delta_j(R/L)^6
      \left({\bf1}_{R\le q}/l_j+{\bf1}_{R>q}\right).
 \end{aligned}}\tag{EZ76}
\]
第一行的平方只对单个标量，指标 \(G_j\) 仍同时要求 \(A=I=j\)。不保证高误差列 \(\alpha_j>0\)，允许空支撑。已筛得的好列照用 EZ66、71、73 的归一及速率。补号的局部费用以右端各列和估计，因为两场的补号差、任一正次幂之差至多涉及两列，梯度逐点至多涉及一列。具体对 \(w_0^{1/8}\) 用末台阶 \((1-\Phi)^{1/8}\) 的 Lipschitz 界，将纤维振幅八次方按各列输入的八次振幅之和支付，故 FO17 仍适用。也可对补号直接用相同的逐场振幅。

取 \(Y\mid U\sim w(U)\)。有
\[
 \boxed{\begin{aligned}
 &\rho(w_I=1,\ I=A)\ge 1-C/X,\qquad
     \max_{0\le j\le M} E_\rho w_j\le C/X,\\
 &I_\rho(Y:U)\ge\log(M+1)-C/X,\\
 &\beta^{-1}\sum_{j=0}^M {\cal F}(w_j)
    +\sum_e I_\rho(Y:U_e\mid U_{e^c})\le C/(XL^2),\\
 &I_\rho(Y:U_D\mid U_{D^c})+\sum_{j=0}^M\|Q_D\sqrt{w_j}\|^2
                           \le (C/X)(R/L)^6 .
 \end{aligned}}\tag{EZ77}
\]
前两行的细节如下。由第一行 EZ76，\(\Pr(U\notin\bigcup_j G_j)\le C/X\)。故 \(\alpha=E_\rho w\) 距 \(p=(0,p_1,\ldots,p_M)\) 的一范至多 \(C/X\)，二范亦然。对 \(M+1\) 点均匀分布 \(\nu\)，由 [B11](../physical-bands140/README.md) 的 \(\sum_{j=1}^M(Mp_j-1)^2\le C\) 知 \(\|p-\nu\|_2^2\le C/X^2\)。所以 \(D(\alpha\Vert\nu)\le (M+1)\|\alpha-\nu\|_2^2\le C/X\)。给 \(U\) 后最多两个号有正权，且在 \(\bigcup G_j\) 上是确定号，故条件熵至多 \(C(\log2)/X\)。末两行对 EZ76 求和即得，含 \(q=0\) 的情况。

由于 \(p_j\asymp X^{-1}\)，再按一个充分小的固定门槛删去 \(t_j>c_*\) 的列，至多丢 \(O(1)\) 列。其余同时满足 \(\rho(G_j)\asymp\alpha_j\asymp\rho(S_j)\asymp1/X\)，以及 \(\xi_j(G_j)\ge1-Ct_j,\ D(\xi_j\Vert\rho)=\log X+O(1)\)。要得到 \(1-O(1/X)\) 的归一平台概率仍用正文预定比例筛选。

最后取 \(a_j={\bf1}_{A=j}/\sqrt{p_j}\)，\(b_j=\sqrt{w_j/p_j}\)，即使某个 \(w_j\) 消失也不除以零。EZ76 还给
\[
 \sum_{j=1}^M\left(\|b_j-a_j\|^2+L^2 l_j\|{\cal D}b_j\|^2\right)\le C .
\]
同一系数向量 \(z\) 的第一项平方可按 \(C\sum_j |z_j|^2 t_j\) 收，因逐场至多两个坐标不为零。梯度项按 \(C\sum_j |z_j|^2 X\widehat\Delta_j/(L^2 l_j)\) 收，因正支撑互斥。此处没有声称全体 \(l_j\) 统一达到 \(\log X\)。
