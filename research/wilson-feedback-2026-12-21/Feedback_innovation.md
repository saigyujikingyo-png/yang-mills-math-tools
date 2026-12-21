# 附录 FI　全测试投影与一步条件算子的谱宽

**PROVED-DRAFT，有限格。** 在 [WS434–435](../wilson-schur-2026-12-21/Wilson_Schur_20261221.md) 的真实 Wilson 后验上证明。只用 $\sigma>0$、源的支撑、作用的一层局部性、$h=df$ 和 $D_m>0$。费用不除以 $D_m$。本附录没有要求相邻层独立或平移不变。

## FI.1　用偏导范数表示条件投影

$X_t$ 为层号 $j_e=t$ 的全部原边，$\mathcal F_t=\sigma(X_s:s\ge t)$，$E_t$ 为相应条件期望。梯度、条件期望和向量块均在各自原边标架中使用。$d_{>t}$、$d_{=t}$ 为构型梯度的相应输出槽，$\delta_\rho$ 是后验伴随。$t=b+1,\ldots,m$，跳跃指标 $j=b+2,\ldots,m$。在标量与一形式的 $L^2$ 正交直和内记
$$
 Q_t=E_t\oplus\mathbf1_{>t}E_t,\qquad
 Z_j=\left(\delta_\rho(\mathbf1_{\ge j}h),\sqrt\sigma\,\mathbf1_{\ge j}h\right),\qquad
 Y_t=\left(y_t,\sqrt\sigma\,\mathbf1_{>t} E_th\right),\quad
 y_t=E_t\delta_\rho h .
$$
$Q_t$ 为递减的正交投影。$A_t=\|Y_t\|^2\ge D_m>0$，因为两张远端片可在 $\mathcal F_t$ 读出。

定义 $\mathcal H_t$ 为光滑 $\mathcal F_t$ 标量在以下范数下的完备化，$B_t$ 为等距映射，
$$
 \|u\|_t^2=E|u|^2+\sigma^{-1} E|d_{>t}u|^2,
 \qquad B_t u=(u,-\sigma^{-1/2}d_{>t}u).
 \tag{FI1}
$$
每张基本面所含边层号之差至多一。若 $j_e>t$，则 $e$ 与被积分的 $j_f<t$ 的边不共面，条件密度中直接读 $e$ 的因子在归一化时消去。于是 $d_{>t}E_t u=\mathbf1_{>t} E_t du$。从 $\delta_\rho h=G_b-\sigma f$ 及 $d_{>t}G_b=0$ 得 $B_t y_t=Y_t$。一步算子及其域为
$$
 T_j=E_j:\mathcal H_{j-1}\longrightarrow\mathcal H_j,\qquad
 Q_j B_{j-1}=B_jT_j,\qquad y_j=T_jy_{j-1}.
 \tag{FI2}
$$
故 $T_j$ 是收缩，平滑测试上的关系延拓到完整空间。注意 $B_t\mathcal H_t$ 自身未被假定为嵌套子空间。

若 $i\le t$，对任意 $\mathcal F_t$ 可测标量与 $\delta_\rho(\mathbf1_{<i}h)$ 分部，其内积为零，故 $Q_tZ_i=Y_t$。若 $i>t$，对任意 $u\in\mathcal H_t$ 有 $\langle Z_i,B_tu\rangle=0$，因为标量分部项与一形式配对正好抵消。因此
$$
 \langle Z_i,B_tu\rangle
 =\mathbf1_{i\le t}\langle y_t,u\rangle_t,\qquad
 A_{j-1}-A_j=\|Y_{j-1}-Y_j\|^2>0 .
 \tag{FI3}
$$
严格性由 $Z_j$ 与 $Y_{j-1}$ 和 $Y_j$ 的配对分别为 0 和 $A_j$ 得到。只在 $i>t$ 时，正交性是对图空间 $B_t\mathcal H_t$，不能偷换为对 $Q_t$ 的整个值域。

## FI.2　正交分层及其精确代价

置
$$
 \mathcal E_j=\overline{(1-Q_j)B_{j-1}\mathcal H_{j-1}},
 \qquad
 \mathcal E=B_m\mathcal H_m\oplus\bigoplus_j\mathcal E_j .
$$
$\mathcal E_j$ 包含于 $Q_{j-1}-Q_j$ 的值域，故这些和正交。令 $P_{\mathcal E}$ 表示正交投影，$W_j=P_{\mathcal E_j}Z_j$，$\gamma_j=\|W_j\|^2$，$\Delta Y_j=Y_{j-1}-Y_j\in\mathcal E_j$。由（FI2–3），
$$
 P_{\mathcal E_j}Z_i=\begin{cases}
    \Delta Y_j,& i<j,\\
    W_j,& i=j,\\
    0,&i>j.
 \end{cases}
 \qquad
 \langle W_j,\Delta Y_j\rangle=-A_j .
 \tag{FI4}
$$
第一行用 $Q_{j-1}Z_i=Y_{j-1}$ 和 $Q_jZ_i=Y_j$，末行分别用 $B_{j-1}$ 与 $B_j$ 的正交性。又 $P_{B_m\mathcal H_m}Z_i=Y_m$，相加即
$$
 P_{\mathcal E}Z_i=Y_i+W_i,\qquad
 \boxed{\quad
 \langle P_{\mathcal E}Z_i,P_{\mathcal E}Z_j\rangle
  =\mathbf1_{i=j}(A_j+\gamma_j).
 \quad}
 \tag{FI5}
$$
例如 $i<j$ 时 $\langle Y_i,Y_j\rangle=A_j$ 与 $\langle Y_i,W_j\rangle=-A_j$ 抵消。由投影定义，
$$
 \gamma_j=\sup_{u\in\mathcal H_{j-1}}
   \frac{|\langle y_j,T_j u\rangle_j|^2}
        {\|u\|_{j-1}^2-\|T_j u\|_j^2}.
 \tag{FI6}
$$
分母为零者略去，此时分子也为零。令 $a=T_j u,\ v=u-a$。分母恰为
$$
 E|v|^2+\sigma^{-1}\big(E|d_{=j}u|^2+E|d_{>j}v|^2\big).
$$
对光滑 $u$，分子开平方等于 $|\langle \mathbf1_{=j}h,d_{=j}a\rangle|$，只需对 $Z_j$ 与 $B_j a$ 分部。一般 $a$ 未保证 $j$ 层导数有界，故（FI6）用图内积定义。取 $u=y_{j-1}$ 恢复 $\gamma_j\ge A_j^2/(A_{j-1}-A_j)$。

若
$C_j=\beta E\sum_{j_e=j,j_f=j-1}H_{ef}(h_e,h_f)$，
由 [HF1](../wilson-filling-2026-12-21/Schur_Hessian.md) 的等号对任意实数列 $w_j$ 及 $\phi_e=\sum_{j\le j_e} w_j$ 有
$$
 \sum_j [C_j-A_j-\gamma_j] w_j^2
 =\left\|(1-P_{\mathcal E})\sum_jw_jZ_j\right\|^2
 +\frac12 E\sum_{e,f}(\phi_e-\phi_f)^2\|\nabla_f h_e\|_{\rm HS}^2 .
 \tag{FI7}
$$
跨层块在 $C_j$ 只计一次。右端各项非负。此处把各投影同时计入，并未重复收取不同层上的同一段响应。

## FI.3　一步损耗的谱分散

$R_j=T_j^*T_j$ 中的伴随在（FI1）两侧各自的范数下取。$0\le R_j\le1$，记 $\mu_j$ 为单位向量 $y_{j-1}/\sqrt{A_{j-1}}$ 的 $R_j$ 谱测度。令
$$
 \bar q_j=\int q\,d\mu_j(q)=A_j/A_{j-1},\qquad
 L_j=(1/A_j-1/A_{j-1})^{-1}.
$$
则
$$
 \begin{aligned}
 \gamma_j&=A_{j-1}\int\frac{q^2}{1-q}\,d\mu_j(q),\\
 A_j+\gamma_j
 &=A_{j-1}\int\frac{q}{1-q}\,d\mu_j(q)\\
 &=L_j+\frac{A_{j-1}}{(1-\bar q_j)^2}
      \int\frac{(q-\bar q_j)^2}{1-q}\,d\mu_j(q).
 \end{aligned}\tag{FI8}
$$
确实，（FI6）中分子为 $|\langle R_j y_{j-1},u\rangle_{j-1}|^2$，分母为 $\|(1-R_j)^{1/2}u\|_{j-1}^2$。有限格上 $\gamma_j\le\|Z_j\|^2$，故 $y_{j-1}$ 在 $q=1$ 处无原子。先取 $u=\mathbf1_{q\le1-\epsilon}(R_j)(1-R_j)^{-1}R_j y_{j-1}$ 再令 $\epsilon\downarrow0$ 得下界，反向由谱 Cauchy。第三行由 $1/(1-q)$ 在 $\bar q_j$ 处展开到一阶并保留精确余项。没有假设 $R_j$ 有一致谱隙。

因此一步实际增益等于标量增益，当且仅当 $\mu_j$ 是单点质量。写 $s_j=1-\bar q_j$，则
$$
 \int\left|\frac{1-q}{s_j}-1\right|d\mu_j(q)
 \le\sqrt{\bar q_j\frac{A_j+\gamma_j-L_j}{L_j}}
 \le\sqrt{\bar q_j\frac{C_j-L_j}{L_j}} .
 \tag{FI9}
$$
这是对 $(q-\bar q_j)/\sqrt{1-q}$ 和 $\sqrt{1-q}$ 用 Cauchy。它约束相对损耗而非仅约束 $q$ 自身。若多步费用接近标量最小值，就必须检查整个一步算子在相应指定向量上是否近乎单一损耗。$R_j$ 是条件投影与图范数产生的算子，不是物理转移矩阵。

## FI.4　只需一层函数的可计算证人

令 $S_t=E_tG_b$、$d_t=\|S_t\|^2$、$g_t=E[\delta_\rho h\mid X_t]$、$b_t^*=\langle g_t,S_t\rangle$。作用至多跨一层，故条件于 $X_t$ 时近端和远端分离，$S_t$ 只依赖 $X_t$。$S_m$ 在（435）的几何中只读两张远端空间片，因为从 $m-1$ 层跨到 $m$ 层的面仅读 $m$ 层的空间边。各 $X_t$ 包括两臂的全部同层边，不能把臂彼此视为独立。

记 $K_j u=E[u(X_{j-1})\mid X_j]$，其伴随取相应两层真实边际的普通 $L^2$ 范数。取（FI6）中的 $u=u(X_{j-1})$，此时 $T_j u=K_j u$，两个图范数均只剩标量部分。故
$$
 \gamma_j\ge
 \left\langle g_j,\frac{K_j K_j^*}{1-K_j K_j^*}g_j\right\rangle
 \ge \frac{(b_j^*)^2}{d_{j-1}-d_j} .
 \tag{FI10}
$$
中项以谱截断解释，常数方向略去，证明同（FI8）。右端取 $u=S_{j-1}$，因 $K_j S_{j-1}=S_j$。分母严格正，若为零则 $S_{j-1}=S_j$ 几乎处处。两层的联合密度处处为正，故二者必为常数。中心化源及 $d_m>0$ 排除这一点。

与标量增益同时使用时，不能将（FI10）直接加到 $L_j$ 上。定义 $\Delta x_j=x_{j-1}-x_j$，$p_j=b_j^*/A_j$。在 $\mathcal E_j$ 取 $\Delta Y_j$ 及 $(S_{j-1}-S_j,0)$ 两个向量。它们的 Gram 矩阵和 $W_j$ 在其上的配对列分别为
$$
 \begin{pmatrix}\Delta A_j&\Delta b_j^*\\
                 \Delta b_j^*&\Delta d_j\end{pmatrix},
 \qquad -\binom{A_j}{b_j^*}.
$$
由正交化得可与 $L_j$ 相加的下界
$$
 \boxed{\quad
 A_j+\gamma_j-L_j\ge
 \frac{(b_j^*-A_j\Delta b_j^*/\Delta A_j)^2}
      {\Delta d_j-(\Delta b_j^*)^2/\Delta A_j}
 \ge L_j^2\frac{(p_{j-1}-p_j)^2}{\Delta d_j}.
 \quad}\tag{FI11}
$$
若中间分母为零，投影相容性迫使分子为零，商取零。这里使用 $b_j^*-A_j\Delta b_j^*/\Delta A_j=L_j(p_j-p_{j-1})$。对任意 $b+1\le u<v\le m$，用 $w_j=1/L_j$ 于 $u<j\le v$，其余取零，结合（FI7）及 Cauchy 得
$$
 \sum_{j=u+1}^v\frac{C_j-L_j}{L_j^2}
 \ge \frac{(p_v-p_u)^2}{d_u-d_v}
    +\frac12 E\sum_{e,f}
      (\phi_e-\phi_f)^2\|\nabla_f h_e\|_{\rm HS}^2 .
 \tag{FI12}
$$
这条取值依赖累计电阻的检验是有限格等式的推论。$w_j$ 并非预先给定的光滑测试，不能直接把（507）用于它。

最后，$p_t$ 所读的物理内容有精确公式
$$
 b_t^*=d_t-\sigma\langle f,S_t\rangle
      =A_t+\sigma\langle\mathbf1_{=t}h,d_{=t}E_tf\rangle .
 \tag{FI13}
$$
确实 $S_t=y_t+\sigma E_t f$，所以 $b_t^*=\|y_t\|^2+\sigma\langle\delta_\rho h,E_tf\rangle$。分部后 $>t$ 的项由梯度交换恰为 $\sigma\|\mathbf1_{>t}E_th\|^2$，剩下等层项。此式没有赋予等层项固定符号。所有推论都允许一步条件谱集中，亦未从 Wilson 局部几何直接推出（FI8）中的严格统一剩余。

**复算。** [verify_feedback_innovation.py](verify_feedback_innovation.py) 验证有限维嵌套投影、条件收缩的谱恒等式和两向量改进。它是代数核对，不把有限矩阵当作真实 Wilson 后验。
