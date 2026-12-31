# 同时调用正比例的真伙伴

ED117–138。这里是较强的删支结论。仍在 [原匹配核 RT1](../physical-return171/MATCH.md) 上，原真号、首次时间 \(m=m_A\)、平稳律、普通 S1 及 \(p_h(1)=O(1/X),\ \log m=o(V)\) 同 [ED76–79](LINES.md)。这一页无需 TT 的相位估计、SF39 或任何小倾斜输入。只用原格真实独立起点、原核的两两费用和 [ZR1–5](../physical-zero173/CURRENT.md)。副本数是本页的实质限制。以下
\[
              L^2\lesssim N=n-1\le V,\qquad n\ \text{偶}.
 \tag{ED117}
\]
上端只为简化指数小尾项，原目标 \(N\asymp L^3/\beta^2\) 在此范围内。取 \(\nu\) 为单线 ED77 的 \(I_\gamma^2\) 改权律。定义
\[
 A(y)=V+\operatorname{var}_t y,\qquad
 C_a(y)=V+\mathscr E_{a\sqrt V}(y),\quad
 \Theta_a(y)=\frac{C_a(y)}{A(y)},\qquad a>0 .
 \tag{ED118}
\]
与 [ED104](SPEED.md) 的关键区别是平滑带宽现在只取常数倍 \(\sqrt V\)，跟 \(N\) 无关。\(y(t)=\beta S(X_t)\) 未除体积。

**定理。** 令 \(\ell_N=1-\Gamma_m^{(n)}+p_h(1)+e^{-cV}\)。每个固定 \(a>0\)，任意 \(K\ge1\) 均有
\[
 \boxed{\quad
 \Pr_\nu\{\Theta_a(y)\le K N\}^2\le C_a'(1+K)\,\ell_N .
 \quad}                                                          \tag{ED119}
\]
\(c>0\) 可取充分小的绝对常数。常数可依赖 ED117 中固定的下端因子。按 ED79 此式对原 SF18 星号律也成立。故在亏损趋零支上
\[
 \boxed{\quad
 \frac{V+\mathscr E_{a\sqrt V}(y)}{N(V+\operatorname{var}_t y)}
              \longrightarrow+\infty\quad\text{依星号概率}.
 \quad}                                                         \tag{ED120}
\]
另采用 [ED151–160](PHASE.md) 时可取更低的副本下端。上式分子可用 [ED97](LINES.md) 的单轨道二次规划和有限对偶检验。不需 \(N\) 份的高维联合经验律作输入。

以 [ED115](SPEED.md) 的 \(\alpha_j\) 记同一线上的未改时速度正弦系数，取 \(M_0=V/256\)，有
\[
 \frac{1+(m/256)\sum_{j\ge1}\alpha_j^2}
 {N[1+(m/256)\sum_{j\ge1}\alpha_j^2/(\pi^2j^2)]}\to\infty,
 \qquad
 \frac{\sum_{j\le C\sqrt N}\alpha_j^2}{\sum_{j\ge1}\alpha_j^2}
                  \longrightarrow0
                 \quad\text{依星号概率，任意固定 } C .
 \tag{ED121}
\]
首式由 \(\mathscr E\le\int|\dot y|^2\)。首式也给 \(m\sum\alpha_j^2/N\to\infty\)，故分母零的线质量趋零。再用 \(j^{-2}\ge1/(C^2N)\) 得次式。\(N\asymp L^3/\beta^2\) 时，所有 \(j\lesssim L^{3/2}/\beta\) 的慢模只能占渐消比例。更小的 \(N\asymp L^2\) 已强制 \(j\lesssim L\) 同样消失。第 [173 轮 ZR85–89](../physical-zero173/LOW.md) 的表是重计时后的绝对量，且针对固定两份。这里是原时间和增长副本数下的相对量，二者没有直接的反向代入。

## 1　不随被测份数变坏的比较

令 \(k=J+1\le s,\ n=k+s\)，前 \(k\) 份记为 \(U_0,\ldots,U_J\)，另 \(s\) 份为储备，\(Z_1\) 是实际第二份。下文 \(J\asymp_a N\)，比例可以很小。记
\[
 B=sM_0,\qquad Y_\Sigma=\sum_{i=0}^J Y(U_i),\qquad
 f=b(U_0),\qquad v=b(U_0)-b(Z_1).
 \tag{ED122}
\]
在 [BT1–3](../physical-bath171/PIN.md) 以 \(Y_\Sigma\) 取中心和权 \(w_l\)，式中 \(A_0\) 足够大且固定。用 \(k\) 份全梯度定义
\[
 \mathcal L_\sigma=\inf_{g_l}\sum_l E_{\rho^k} w_l
             (|f-g_l|^2+m|D^{(k)}g_l|^2) .
 \tag{ED123}
\]
对 \(2\le k\le s\)，一致有
\[
 \mathcal L_\sigma\le C\left[
  (1+L^2/s)\{\langle v,(1-T_n^m)v\rangle+(1+m)e^{-cB}\}
                                                 +p_b(1)\right].
 \tag{ED124}
\]
此处不对任意 \(k\) 份读数宣称同一式。以下给出 BT4 所需的扩展，特别是空间项的消去。

**谱试验和密度。** 从 BT5 取 \(t=m/(1+L^2/s)\)，在 \(k\) 份的 \(H_l\) 上做 \(W_l=\sqrt t D^{(k)} e^{-H_l}(1+tH_l)^{-1} f\)。BT6 的局部势项是 \(k\) 份直和，任一固定阶导数由一槽到其余槽的算子上端仍是常数。总势二阶以上导数的全张量范数至多 \(C_d\sqrt{kV}\le C_d'\sqrt B\)，一阶在 \(\psi''\) 或其导数支撑上用 \(|D Y_\Sigma|^2\le C Y_\Sigma\le C' B\)。因此 BT6 后的非局部余项、加权平滑及 BT11 仍有统一常数。积球曲率的交换仅在同一球内，不取全体球个数的迹。BT3 的上端为一维中心列之和，与 \(k\) 无关。下端非必需，若用 SH34，选 \(A_0\) 使 \(C^{6kV}e^{-A_0 B/4}\) 指数小即可。[RT8–15](../physical-return171/FLOW.md) 只读储备。RT16–18 对所有被测导数再一次只用 \(Y_\Sigma\le C B\) 和上述一阶平方上端。故在 BT7 的 \(U_l=w_l\tau_l W_l\) 上，全部规定阶的加权平方总和至多 \(C Z_l Q_l\)。负读数仍按 ED85 只出常列，BT8 和 BT9 首行不变。

**逐对费用。** 在 [RT23–31](../physical-return171/RETURN.md) 中，速度按被测份分成 \(U_{l,\alpha}\)。记 \(a_{\alpha,x}\) 只收本份在胞 \(x\) 的原力与它的乘积，\(\mathcal N_l\) 为 BT11 左边。下述所有积分带同一个权 \(W_*=w_l^{-1/4}\exp(C_* (Y_\Sigma-c_l)^2/B)\)，它对任何一份的整胞平移不变。由 SH12 的带权形式和固定邻域重叠，
\[
 \sum_{\alpha,x} E W_* |a_{\alpha,x}|^2\le C\mathcal N_l,\qquad
 E W_* |\sum_{\alpha,x}a_{\alpha,x}|^2\le C k M_0\mathcal N_l .
 \tag{ED125}
\]
第一行费用 \(Y_1\) 只对 \((U_\alpha,Z_z)\) 这一对求导。用 RT27–29 消去局部力和储备小分母后，上端用 \(U_{l,\alpha}\) 的有序导数平方，求和 \(\alpha\) 只付一次 \(\mathcal N_l\)。按 \(n-1\) 合计得到因子 \((n-1)/s\le2\)。RT25 两行只在储备对上求导，按 ED125 第二式把 RT31 最后两行的每对上端改为 \(C k M_0^2\mathcal N_l\)。连同确定因子和入选概率，两项合计至多 \(C(k/s)\mathcal N_l\)。例如前两项总系数为 \((n-1)s(s-1)kM_0^2/[B^2(s-1)^2]\le C k/s\)。这些系数不受被测场的额外导数。

**必须先消去空间交叉项。** 余下 RT24 的 \(Y_2\) 只在储备对上求导，用
\[
 F_\alpha=K_* a_\alpha,\qquad
     K_*=\nabla(\nabla^*\nabla)^\dagger,\qquad
                  F_\Sigma=\sum_{\alpha=0}^J F_\alpha .
\]
每个 \(\alpha\ge1\) 的独立四格整移保留原律、\(W_*\)、层权及 \(f=b(U_0)\)，故也与加权标量 \(H_l\) 对易。对速度用梯度等变性，该移位仅把 \(F_\alpha\) 作同样的粗格平移，对其它 \(F_i\) 无影响。每个 \(F_\alpha\) 的全格均值为零。于是每个交叉项至少能对一个未读的被测份作这次平均，
\[
 \boxed{\quad E W_* |F_\Sigma|^2=
       \sum_{\alpha=0}^J E W_* |F_\alpha|^2
                              \le C L^2\mathcal N_l .\quad}
 \tag{ED126}
\]
对被读的 \(U_0\) 不需任何平移不变性。这里独立移位只在二范恒等式中出现，真实中央色始终在同名边。若先在 \(\alpha\) 上做 Cauchy，会让 RT31 第二行多付 \(k\)。按 RT31 该行现在至多付 \(C(L^2/s)\mathcal N_l\)。合并中心仍先对每个末投影及每对总散度用 BT10，再套刚才每层的估计，故没有假设投影与层权对易。由 BT8–11、RT3 即得 BT4 对本 \(v\) 的结论。最后 ED85 的谱去平滑逐字适用，从而 ED124 成立。ED86 及 \(s\asymp N\) 给
\[
                        E_\sigma\mathcal L_\sigma\le C\ell_N .
 \tag{ED127}
\]

## 2　独立校正误差的平方指数

下面一个标量估计用于防止 \(J\) 个雅可比或误差常数直接连乘。设 \((Z_i,H_i,G_i)\) 独立同律，\(E Z_i=0,\ |Z_i|\le b/\sqrt J\)，\(H_i\) 实值平方可积，\(G_i\ge0\) 可积，可与 \(Z_i\) 相关。给定 \(c_0>0\)，取 \(b=b(c_0)>0\) 充分小，\(\Xi=\exp(c_0(\sum_i Z_i)^2)\)。则
\[
 E\Xi (\sum_i H_i)^2\le C[J E H_i^2+J^2(E H_i)^2],
 \qquad E\Xi\sum_i G_i\le C J E G_i .
 \tag{ED128}
\]
证明用标准实高斯 \(g\) 写 \(\Xi=E_g e^{u\sum_i Z_i},\ u=\sqrt{2c_0}g\)。单项矩母至多 \(e^{u^2 b^2/(2J)}\)，且
\[
 |E H_i e^{u Z_i}|
 \le |E H_i|+\frac{b|u|}{\sqrt J}
                             e^{b|u|/\sqrt J}\|H_i\|_2 .
 \tag{ED129}
\]
把对角与非对角项分开。前者用 \(e^{b|u|/\sqrt J} E H_i^2\)，后者用 ED129 的平方，剩余的 \(J-1\) 或 \(J-2\) 个矩母之积至多 \(e^{b^2 u^2/2}\)。取 \(2c_0 b^2<1/2\) 后高斯积分有限。对 \(G_i\) 用同一对角估计。不需 \(H_i\) 的四阶矩。

每条线的原起点和均匀时间改以 \(d\Pi=j_t\,d\rho(U)\,dt\) 计，若有符号还带独立公平概率。ED78 保证总质量一，而且在每个固定时间把 \(X_t\) 推到 \(\rho\)。因此在 \(k\) 份上使用乘积 \(\Pi\) 时，从观测场换元不损任何常数。由 [SH34](../physical-shell169/SHELL.md)，每个给定符号的线均有
\[
 G=\{\max_{0\le t\le1} y(t)\le C_0 V\},\qquad
                        \Pr_\rho(G^c)\le e^{-cV}.
 \tag{ED130}
\]
事实上 \(|D Y|^2\le C\beta V\) 与 ED78 给 \(|y(t)-y(t')|\le C\sqrt{m\beta V|t-t'|}\)。网距取 \((1+m\beta V)^{-1}\)，网数的对数为 \(o(V)\)，在每点用 \(E_\rho e^{Y/2}\le C^{6V}\) 及 ED78。\(C_0\) 固定充分大即可。先按它和 \(k\le s\) 取 \(A_0\)，再取 BT2 的 \(\kappa\)。

对每个 \(y\) 如 ED106 选 \(z\)，但以 \(\sqrt V\) 代替 \(r\)。对全部伙伴另外加同一个常数 \(d=E_\Pi(y-z)\)，使误差中心化。仍有
\[
 |y-z|\le 2(a+1)\sqrt V,\quad
 c_a A(y)\le D_z^2:=\operatorname{var}_t z\le C'_a A(y),\quad
 \|\dot z\|_2^2\le2C_a(y).
 \tag{ED131}
\]
第一份 \(i=0\) 不需中心化。选 \(J=\lfloor c_a''N\rfloor\)，先使 \(k=J+1\le s\)，再使 \(2(a+1)\sqrt{J V/B}\le b(3\kappa)\)。这可以用只依赖 \(a\) 和上述绝对常数的正比例。对伙伴 \(Z_i=(y_i-z_i)/\sqrt B\)，ED128 可用，注意本段 \(Z_i\) 表实数误差，不是储备场。

在全部 \(G_i\) 成立时，\(\sum_{i=0}^J z_i\) 不碰中心截断。标记 \(\chi_l\) 取离此和最近的中心，ED83 及三项平方给
\[
                \chi_l w_l^{-1}\le C_a'\,\chi_l\Xi,\qquad
                  \Xi=\exp(3\kappa(\sum_{i=1}^J Z_i)^2).
 \tag{ED132}
\]
第一份可单独有 \(O(\sqrt B)\) 的误差，仍只动固定常数。这是只付 \(\sqrt J\) 倍误差宽度的步骤。

## 3　参数立方体上的分部

以下固定第一份符号 \(\sigma\)，其它 \(J\) 份各取全新的独立公平符号，动力学和时间 \(m\) 不变。给第一条线定 \(c=C_a(y_0)\)，写
\[
 p(c)= E_\gamma\frac{D_z^2\mathbf1_G}{c+C_a(y)},\qquad
 d_i=\frac{D_{z_i}\mathbf1_{G_i}}{c+C_a(y_i)},\qquad
 J_i(t)=D_{z_i}^{-1}\int_0^t(\bar z_i-z_i)\,dv,\quad
                 \eta_i=J_i/j_i \quad(i\ge1).
 \tag{ED133}
\]
\(E_\gamma\) 为不改权的单线原起点和符号均值，时间已经在 \(D_z\) 中积分。因 ED131，\(D_z^2\lesssim C_a(y)\)，故 \(p(c)\) 有统一上端。用 ED107，有
\[
 H_i=d_i\eta_i\dot z_i,\qquad
 R_i=d_i(\eta_i q_i-\dot\eta_i),\qquad
 E_\Pi H_i=p(c),\quad E_\Pi R_i=0,\quad
 E_\Pi(H_i^2+cR_i^2+c\,d_i^2\eta_i^2|W_i|^2)\le C p(c).
 \tag{ED134}
\]
例如 \(j_i R_i=-d_i J_i'\)，其积分逐线为零。由 \(\|J_i\|_\infty,\|J_i'\|_2\le1,\ \int|W_i|^2\le2\) 和 ED131，最后一式左边至多 \(C E_\gamma d_i^2(C_a(y_i)+c)\)。所有伴随导数都沿相应时间。\(d_i\) 可依赖第一线整段，在参数微分时是常数。

参数立方体中对各 \(i\ge1\) 使用 ED90 的
\(\mathcal V_i=\dot z_i\partial_0-\dot z_0\partial_i\)。它们各自杀死 \(\sum z_i\)。取振幅 \(\xi(t_0)d_i\eta_i(t_i)\) 后相加，以 \(\otimes_{i=0}^J\Pi_i\) 作分部测度。令 \(R_0=\xi q_0-\dot\xi\)，源和向量系数恰为
\[
 S=R_0\sum_{i=1}^J H_i-\xi\dot z_0\sum_{i=1}^J R_i,\qquad
 P_0=\xi W_0\sum_{i=1}^J H_i,\qquad
 P_i=-\xi\dot z_0 d_i\eta_i W_i .
 \tag{ED135}
\]
这里向量配对另带 \(\sqrt m\)。标签的弱分部同 ED93。依起点乘
\[
             \Lambda=\mathbf1_{\cap_{i=0}^J G_i}
                           \frac{I_0}{1+Jp(c)} .
\]
先对标签求和，\(f=b(X_{0,t_0})\) 只读第一份，第二项逐伙伴积分为零。第一项的积分与分部后的量为
\[
 \begin{split}
 E_{\Pi^{\otimes k}}\Lambda S f
 &=\big(E_\Pi\mathbf1_G\big)^{J-1}
     E_{\gamma_0\mid\sigma}\mathbf1_{G_0} I_0^2
                              \frac{Jp(c)}{1+Jp(c)}\\
 &= E_{\Pi^{\otimes k}}\Lambda\sum_l\chi_l
       \left[S(f-g_l)+\sqrt m\sum_{i=0}^J P_i\cdot D_i g_l\right].
 \end{split}                                                     \tag{ED136}
\]
这里第一因子来自未参与该项的其它伙伴，绝不是固定常数的 \(J\) 次幂下端。ED130、ED78 及 \(J\le V\) 使之至少 \(1/2\)。首份 \(\Pi_0\) 条件于 \(\sigma\)，伙伴按独立额外符号积分。

作 Cauchy 时第二因子平方用 ED123，因为所有观察点在乘积 \(\Pi\) 下恰为独立真律。第一因子平方用 ED132，非负上界中去掉伙伴好事件指示，给定第一条线后用 ED128、134。对 \((\sum H_i)^2\) 得 \(C[Jp(c)+J^2p(c)^2]\)，对 \((\sum R_i)^2+\sum d_i^2\eta_i^2|W_i|^2\) 得 \(C Jp(c)/c\)。再用 \(\int|\dot z_0|^2\le2c\) 和 ED78，乘 \(\Lambda^2\) 中剩下的系数，得到与 ED136 第一行同阶的上端。对 \(g_l\) 取下确界，平均 \(\sigma\) 并用 ED127，得
\[
 \boxed{\qquad
 E_\nu\mathbf1_{G_0}
       \frac{Jp(C_a(y_0))}{1+Jp(C_a(y_0))}
                            \le C_a'\ell_N .
 \qquad}                                                        \tag{ED137}
\]
这一步不要求加权分部测度能控制真实核任意多步的密度比，乘积只用于 ED123。

## 4　用同一分布的顺序合并全表

令 \(E=\{G,\ C_a(y)\le K N A(y)\}\)。由 ED131 及 \(\nu\) 的有界密度，取 \(c=C_a(y_0)\) 时
\[
 Jp(c)\ge\frac{c_a'}K\,
                \Pr_\nu\{E,\ C_a(y)\ge c\}.
 \tag{ED138}
\]
确实在右侧事件，\(D_z^2/(c+C_a(y))\ge c_a/(2KN)\)，且 \(J/N\) 固定有正下端。因 \(K\ge1\)，分式 \(x/(1+x)\) 单调，ED137 至少看见常数倍 \(K^{-1}\Pr_{\nu\otimes\nu}\{E_0,E_1,C_a(y_1)\ge C_a(y_0)\}\)。最后一个概率至少为 \(\Pr_\nu(E)^2/2\)。去掉 ED130 指数小尾即得 ED119。没有取随 \(L\) 改变而质量衰减的单个速度区间。

ED120 对剧烈的高频往返仍可能成立。仅凭 ED121 的频率转移不能证明固定两份或这个 \(N\) 下的实际失配。反过来，在这两个副本档，只要按真起点证明有固定星号质量落在 \(\mathscr E_{a\sqrt V}\le C N (V+\operatorname{var}_t y)\)，即可删去整条亏损趋零支。该条件不问热力学压强余项，也不问时间对数是否高于 \(N\)。
