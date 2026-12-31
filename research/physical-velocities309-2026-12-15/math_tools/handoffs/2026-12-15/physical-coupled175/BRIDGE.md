# 两端同窗的真实扩散桥

2026-12-17，狄拉克第 175 轮，JX1–17。沿用[同史次序](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1 无界支](../physical-spectra116/RECORDS.md)及[原式 (29)](../physical-stride168/INPUT.md)。本轮每条路径都由单份原律平稳启动，按其未加权的辅助扩散运行。中间时刻不按作用筛掉路径。特别允许高频反复出入同一作用窗。

## 1　输入和可观察量

四个格圆均长 \(L,\ 8\mid L,\ V=L^4,\ M=V/256,\ \beta\to\infty,\ \beta=O(\log L)\)。空间 \(u(4,8,32)\) 读 \(X=K_j(1)^2/K_j(2)\to\infty,\ X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，\(u=2^j u_0,\ La_{\rm lat}=16u\)。先定物理前缀、精度和几何，同一原史内先取充分晚的参考外盒、再取足够细的相容格，随后扩盒、增长物理层。保留指定支撑相、共用的四体积减法、点规、平移、完整 Gauss 迹、通量、重数和首根一份。物理传递热长另记。

取单位 \(S^3\) 上的基本表示 \(SU(2)\)，正边概率 Haar，正向面各一次，实部为半迹。用 [JC1–4](../physical-current174/INPUT.md) 的符号
\[
 Y=\beta\sum_p(1-\operatorname{Re}P_p),\quad \rho=e^{-Y}/Z,\quad
 D=\beta^{-1/2}\nabla,\quad f=DY,\quad \delta=D_\rho^*,\quad
 H=\delta D,\quad P_t=e^{-tH}.
 \tag{JX1}
\]
\(U_t\) 的生成元为 \(-H\)。\(A\) 是两原片 \((-L/8,L/8)\) 上的硬号，\(h=e_A\) 为标准基向量。设
\[
 p_h(t)=\Pr(A(U_0)\ne A(U_t)),\qquad
 m=m_A=\min\{j\in\mathbb N:p_h(j)\ge1/4\},\qquad
 p_h(1)\le C/X,\quad m\gg L^2,\quad \log m=o(V).
 \tag{JX2}
\]
双份实际核 \(T=(K\otimes K)P_{\diamond,C}(K\otimes K)\) 的 \(K\) 是原回文角扫描。中间预定整色逐根只给定外部和两份同名根各自的六钉内积之和重抽这一对。记 \(J h=h(U)-h(Z)\)，\(G\) 为所有所用单根角向及同名根对的亏投影之和。\(\Gamma_m\) 为所有异号无序对的标准反对称列在 \(T^m\) 下的平均留存，原序扣去换序。按 [SH5–6](../physical-shell169/DUAL.md)
\[
 1-\Gamma_m\ \ge\
 c\inf_w\big(\|Jh-w\|^2+m\langle w,Gw\rangle\big).
 \tag{JX3}
\]
内积用两份同参独立真根出发的原律。取 Hilbert 列时各项按列平方求和。下文 \(m\) 既是 JX2 的辅助时长，也是 JX3 的真实整数次数，不用放大。

取 \(P=1\)，或 [JC11–13](../physical-current174/FILTER.md) 允许的任意**固定实多项式** \(P(0)=1,\ \langle P(2\lambda)^2\rangle_{\rm B}\le1\)，\(\lambda(k)=4\sum_\mu\sin^2(k_\mu/2)\)，均值取细格 Brillouin 区。置
\[
 y=Y/\sqrt M,\qquad r=P(H)Y/\sqrt M,\qquad z=y-r .
 \tag{JX4}
\]
它们逐格可由原作用有限旋转计算，见 [JC69](../physical-current174/VALUES.md)。\(P=1\) 时 \(r=y,\ z=0\)。取 \(A_0\) 充分大，\(\Omega=\{Y\le A_0 V\}\)。由 [JC14–16、22](../physical-current174/FILTER.md)，\(\rho(\Omega^c)\le Ce^{-cV}\)，在 \(\Omega\) 上 \(|r|\le C_P\sqrt M\)。固定 \(D_0\ge1\)，取整窗
\[
 u_l=\mathbf1_{\Omega}\mathbf1_{\{|r-l|\le D_0\}},\quad
 v_l=u_l h,\qquad
 S_D=E\sum_l u_l(U_0)u_l(U_m)\mathbf1_{\{A_0'\ne A_m'\}},
 \quad A_t'=A(U_t).
 \tag{JX5}
\]
\(l\) 走 \(|l|\le A_*\sqrt M\) 内的整数，取 \(A_*\) 足以覆盖 \(\Omega\) 内所有可能的窗中心。用下标 \(D\) 表示半宽 \(D_0\)。任一点被覆盖至多 \(n_D=2\lceil D_0\rceil+1\) 次，故
\[
 \Pr\{A_0'\ne A_m',\ |r_m-r_0|\le 2D_0-1\}-Ce^{-cV}
 \le S_D\le n_D\Pr\{A_0'\ne A_m',\ |r_m-r_0|\le 2D_0\}.
 \tag{JX6}
\]
直接在两端实数中点就近取整即可。这里只要求两端落在同一窗，与它相隔许多窗的中间场也在积分内。

## 2　单份桥的反对称流

固定小 \(0<s\le1/2\)，其选择在 [JX42](LIFT.md)。记 \(\sigma=s/2,\ I=[s,m-s]\)，设
\[
 F_{l,t}=P_tu_l,\qquad G_{l,t}=P_tv_l,\qquad
 \alpha_{j,l,t}=P_t(u_l\mathbf1_{A=j}),\qquad
 H_{j,l}=u_l(h-e_j).
 \tag{JX7}
\]
\(G_{l,t}\) 为向量，\(e_j\) 恒定。对每个 \(l\) 取原场上的向量值一形式
\[
 \begin{split}
 W_l
 &=\frac1{\sqrt m}\int_I
     \big(F_{l,m-t}D G_{l,t}-G_{l,m-t}D F_{l,t}\big)\,dt\\
 &=\frac1{\sqrt m}\int_I
              \sum_j\alpha_{j,l,m-t}\,D P_t H_{j,l}\,dt,\\
 q_l&=\sqrt m\,\delta W_l
       =F_{l,m-s}G_{l,s}-F_{l,s}G_{l,m-s}.
 \end{split}
 \tag{JX8}
\]
第二行按另一端的号求和。第三行用
\(\delta(F D G-G D F)=F HG-G HF\)，在含 \(D F_{l,t}\) 的项先交换 \(t\) 和 \(m-t\)，所得为 \(-\partial_t(F_{l,m-t}G_{l,t})\) 的积分。两端按真实时刻读，舍起、末各 \(s\) 只为微分。给 \(U_t\) 后两侧条件独立，反向仍用 \(P_t\)，因此
\[
 \begin{split}
 \sum_l\langle h,q_l\rangle
 &= E\sum_l u_l(U_0)u_l(U_m)
       \big\langle h(U_s)-h(U_{m-s}),h(U_0)\big\rangle\\
 &= S_D+O_D(1/X),\qquad
 |q_l|\le2F_{l,s},\qquad \sum_l |q_l|\le2n_D .
 \end{split}
 \tag{JX9}
\]
在首行第二项用一次平稳时间反转也可等价写成 \(-\langle h(U_s),h(U_m)\rangle\)。真号在任一短端变化的概率至多 \(p_h(1)\)。无需在每个标签上另给下端。

## 3　换号发生时，哪些时刻的偏离要收费

给初场 \(U\) 的时长 \(\sigma\) 条件方差记作
\(\operatorname{Var}^{\sigma}_U g=P_\sigma |g|^2(U)-|P_\sigma g(U)|^2\)。它也等于两条独立真短分支末端读数之差的均方一半。设
\[
 B_l(U)=\int_I\sum_j\alpha_{j,l,m-t}(U)
                  \operatorname{Var}^{\sigma}_U(P_{t-\sigma}H_{j,l})\,dt,
 \qquad
 \nu(E)=\sum_l E_\rho\, \mathbf1_\Omega
             \mathbf1_{\{|r-l|\in E\}} B_l .
 \tag{JX10}
\]
只用真实单份条件概率。这里的两条短分支是估算条件方差的方法，核中没有新增副本。对任何 Borel 集 \(E\subset[0,\infty)\)，有
\[
 \begin{split}
 \sum_l E_\rho B_l &\le 4\sigma n_D,\\
 \nu(E)&\le 2 E\sum_l u_l(U_0)u_l(U_m)
  \mathbf1_{\{A_0'\ne A_m'\}}
  \int_I \mathbf1_{\{|r(U_{m-t})-l|\in E\}}\,dt .
 \end{split}
 \tag{JX11}
\]
首行用 \(\operatorname{Var}(G-e_j F)\le2\operatorname{Var}(G)+2\operatorname{Var}(F)\)、\(\sum_j\alpha_j\le1\)，对 \(g=v_l,u_l\) 分别用
\[
 \int_I E_\rho\operatorname{Var}^{\sigma}_U(P_{t-\sigma}g)\,dt
 =\int_I(\|P_{t-\sigma}g\|^2-\|P_tg\|^2)\,dt
 \le \sigma\|g\|^2 .
 \tag{JX12}
\]
次行用条件 Jensen，上端为 \(P_t |H_{j,l}|^2=2P_t(u_l\mathbf1_{A\ne j})\)，再从中间场向前后看。未把可能很长的 \(m\) 乘入首行。次行只给必要的实际占用量，对长时间内的无关波动可能很松。

**任意固定阶导数。** 对所有 \(d<\infty\)，逐场有
\[
 \boxed{\qquad
       \sum_{k=0}^d |D^k W_l|^2\le C_{d,s} B_l,\qquad
                  B_l\le 4m .\qquad}
 \tag{JX13}
\]
导数范数含所有自由指标。为见没有多付号数，在给定 \(U\) 后取任意常值 Hilbert 向量 \(c_j\)。由 [ZR30](../physical-zero173/WEIGHT.md)，对 \(v=m-t\ge s\)
\[
 \left|\sum_j (D^k\alpha_{j,l,v})(U)\otimes c_j\right|^2
 \le C_{k,s}\sum_j\alpha_{j,l,v}(U)|c_j|^2 .
 \tag{JX14}
\]
确实先用 \(P_\sigma P_{v-\sigma}\) 于 \(u_l c_A\)，再条件 Jensen。\(k=0\) 也成立。对于 \(b\ge1\)，在 \(D^b P_\sigma\) 的输入里减去给定 \(U\) 后的常数 \(P_tH_{j,l}(U)\)，得
\[
 |D^b P_t H_{j,l}(U)|^2
       \le C_{b,s}\operatorname{Var}^{\sigma}_U(P_{t-\sigma}H_{j,l}).
 \tag{JX15}
\]
按 Leibniz 展开 JX8 第二行，每项先对未求和的 \(j\) 取 \(c_j=D^bP_t H_{j,l}(U)\)，再用 JX14–15。此处 \(b\ge1\) 由原来的一个梯度保证。时间 Cauchy 的系数 \(|I|/m\le1\) 给 JX13。尤其 JX11 的占用只能来自两端号不同的路径，亦控制所有回到 (29) 所需的有限阶导数。

## 4　端源可以用固定指数

在 \(\Omega\) 上 \(|Dr|+|Dz|\le C_P\)。将 \(r\) 乘上 \(\psi(Y/V)\)，其中 \(\psi\) 在 \([0,A_0]\) 为一，超过 \(2A_0\) 为零，得全域 Lipschitz 的 \(\bar r\)，因 \(|D Y|\le C\sqrt Y\) 以及 JC15。有任意预定 \(a>0\) 和充分小的固定 \(s>0\) 使
\[
 \sum_l E_\rho \mathbf1_{\Omega} e^{a(r-l)^2}|q_l|^2\le C_{P,D,a}.
 \tag{JX16}
\]
证明对 \(v_t=P_tu_l\) 求导
\[
 \frac d{dt}\int e^{a(t)(\bar r-l)^2}v_t^2\,d\rho
 \le \int e^{a(t)(\bar r-l)^2}
     \left[-|Dv_t|^2+\big(a'(t)+C_P a(t)^2\big)(\bar r-l)^2 v_t^2\right]d\rho .
 \tag{JX17}
\]
只用分部和 Young。令 \(a(0)=2a,\ a'=-C_Pa^2\)，选 \(s\) 使 \(a(s)\ge a\)，用 JX5、9 即得。允许指示输入，有限格上通过强连续取 \(t\downarrow0\)。这个选择不要求已知长时的作用尾。

