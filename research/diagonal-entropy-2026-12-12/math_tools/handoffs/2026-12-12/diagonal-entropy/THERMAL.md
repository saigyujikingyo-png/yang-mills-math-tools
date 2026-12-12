# 从一条行的预算到每个支撑相

## 1. 具体假设和主结论

沿用用户指定十月构造及[第 54 轮第 1 节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)的局域有界代理和支撑相输入。每个群单列。在原 \(R^4\) 势上取短圆热迹 \(Z(t)\)，空间三轴仍为 \(R\)，裸参数和格距原样保留，时间转移除以同一最大本征值。记 \(L(t)=\log Z(t)\)，\(\mathcal H(R)\) 为 [ROUNDING (5)](ROUNDING.md) 的等体积矩形费用。

**结论。** 若某支撑相在 \(0<E<g\) 有谱，则存在 \(c_g>0\)，在原体积提取的每个充分大 \(R\)，其全部充分细格上，
\[
 \boxed{L(t)\ge c_g\min\{R,\ R^3 e^{-g t}\},\quad 0<t\le R/2 .}    \tag{15}
\]
还有常数 \(h_g>0\)。若该格满足 \(\mathcal H(R)\le h_g R\)，则
\[
 \boxed{L(t)\ge c_g\min\{R^2,\ R^3 e^{-g t}\},\quad 0<t\le R/2 .}  \tag{16}
\]
允许缩小同一常数。结论仅为低窗存在时的下端。未给真实弱裸耦合的上端。

对 \(t_R\sim C\log R\)，若
\[
 \liminf_R\liminf_{a\to0}
     \log(1+S_2(t_R))/\log R\le\delta<1,
\]
则 (15) 给所有支撑相共同
\[
                           \Delta_\xi\ge (3-\delta)/C .            \tag{17}
\]
只要 \(S_2(t_R)=o(R)\) 沿相同二重次序，就得 \(2/C\)。若在实现热熵上端的同一提取上另有 \(\mathcal H(R)=o(R)\)，则 (17) 允许 \(\delta<2\)，且 \(S_2(t_R)=o(R^2)\) 给 \(1/C\)。这些说法只要求无界的原体积以及每个这种体积上的任意细格，不能用每盒截到一档而不知其收敛。两个上端不能各走各的子列。证明都是在假定存在更低的支撑相后，选 \(g\) 严格夹于该相谱底与目标之间，使用 \(S_2(t)\ge L(t)\)。

## 2. 固定有界代理与热标签

选 \(g_0<g\) 仍有低窗。第 54 轮给实源 \(U\)，在固定时间正带内，空间各轴在半宽 \(w\) 内，模至多一。可在此直接使用第 54 轮的各轴六次差，从 \(y,z\) 中各取出一次归一差供 [DIAGONAL](DIAGONAL.md) 使用。其余差都收入 \(W\)，模上界一。原固定几何的对跖反射矩满足
\[
 Q_0=E[(\Theta U)U]\ge q_*>0,\qquad Q_4>e^{-4g_0}Q_0,\qquad
 Q_s=E[(\Theta U)\tau_s U].
\]
这一步使用相支撑、稠密性、Lorentz 轨道、固定分离布局的两次极限和有界逼近，不凭裸磁面单词代替。下面不要求非线性条件律跨格收敛。

固定一个大的物理整数 \(A\ge 4\)。\(N=R/a,\ l=N/4,\ p=A/a,\ n=l-p\)，沿构造均为整数。以下 \(n\) 是端点移动的格数，非短圆长度。对所有 [LABELS](LABELS.md) 的位置，取初态两端为 \(0,l\)，独立向外移动至 \(-u,v\)，\(0\le u\le p,\ l\le v\le l+n\)。定义
\[
 P_i=E[U_i\mid X_{-u},X_v],\quad D=E P_i^2,\quad f_i=P_i/\sqrt D .
\]
同一布局各位置的 \(D\) 相等。每移一步，新预测是旧预测对新两端的条件均值。末端 \((-p,N/2-p)\) 对跖，故由原对跖反射及同圆对数凸性
\[
                1\ge D\ge Q_{2A}\ge q_*e^{-2g_0 A}=:q .          \tag{18}
\]
这里使用初始长度 \(N/4\)、末端长度 \(N/2\) 的源弧。若从对跖起步再扩到四分之三圆，末端就要用另一公式。

令 \(Y_i=f_i+\tau Z_i\)，\(Z_i\) 为独立实标准高斯，与前述符号的辅助随机性独立。令
\[
 \nu=M^{-1}\sum_i E\,{\rm Var}(f_i\mid Y_{<i}).
\]
有
\[
 D(1-\nu)\le Q_<+(r\tau^2)^{-1}.                               \tag{19}
\]
证明如下。\(Y\) 只读两端另加噪声，所以 \(E[U_i|Y_{<i}]=\sqrt D E[f_i|Y_{<i}]\)。扩大预测域到全部 \(Y\) 和 \(B_{<i}\)，先按 \(B_{<i}\) 正交分解。新增项至多 \(2I(B_i;Y|B_{<i})/r\)，由二点条件均值差的 Pinsker 界得到。链式求和后
\(I(B;Y)\le I(\Omega;Y)\le M/(2\tau^2)\)，最后以独立零均值高斯为参照。得到 (19)。这沿用[弱标记证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/642680d13d0bc729c83a87b7f053ac72b79fdbed/research/entropy-posteriors-2026-12-12/math_tools/handoffs/2026-12-12/entropy-posteriors/SIGNS.md)，使用严格前缀 \(Q_<\)，不能倒换条件和。

## 3. 两端试态的有限式

为方便独立检查，复述[两片熵证明 (1)–(11)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)的关键动作。与表长无关。令两端联合密度为 \(\mu_d=K_d K_{N-d}/Z(R)\)，\(K_d=T^d\) 为格步核，\(d=u+v\)，核的乘积逐点进行。试态为
\[
   \Psi=\sqrt{\mu_d}\bigotimes_{i=1}^{M}
           (\cos(\varepsilon f_i),\,\sin(\varepsilon f_i)).
\]
约掉寄存器得到秩至多 \(2^M\) 的两片态 \(\sigma\)。取 \(B=q^{-1/2},\ 2B\varepsilon<\pi/2,\ z=\varepsilon^2(B^2+\tau^2)<1/2\)，并记
\[
  \mathcal I=e^{-2\varepsilon^2\tau^2}{\rm sinc}^2(2B\varepsilon)
                                       \log((1-z)/z),\quad
  \Lambda=t/[a(1-\zeta)],\quad 0<\zeta<1 .
\]
对 \(u,v\) 取两个独立的归一梯形权（端点半权），上横线记其平均。对 \(0<t\le R/4\) 有
\[
 M\varepsilon^2\!\left[
      \mathcal I\bar\nu-
      \frac{\Lambda}2\sec^2(2B\varepsilon)(1/p+1/n)\log(1/q)
      \right]
 \le(2+2\Lambda/n)L(t)+\log(1+2^M e^{-\Lambda\zeta}).             \tag{20}
\]

* 熵下端。寄存器整体和两片态的熵相同。给各寄存器加角度 \(\varepsilon\tau Z_i\) 并忘掉噪声，由数据处理，原熵至少是端片经典标签与新寄存器的互信息。前面各寄存器可由 \(Y_{<i}\) 制备，用强次可加性将当前寄存器的条件熵下控为给定 \(Y_{<i}\) 后的熵。记 \(d_0=e^{-2\varepsilon^2\tau^2}\)。给定前缀时，小本征值由 \((1-d_0)/2\) 增至 \((1-d_0|E[e^{2i\varepsilon f_i}\mid Y_{<i}]|)/2\)，不超过 \(z\)。用同一前缀下两份独立差及 \(|f_i|\le B\)，增量至少 \(d_0\varepsilon^2{\rm sinc}^2(2B\varepsilon){\rm Var}(f_i\mid Y_{<i})\)。二元熵导数在 \(z\) 处给出 \(S(\sigma)\ge M\varepsilon^2\mathcal I\nu\)。
* 背景项。移一端一步，三片真律 \(\Pi\) 的密度为 \(K_d(x,y)T(y,z)K_{N-d-1}(z,x)/Z(R)\)。与 \(\sqrt{\mu_d(x,y)}T(y,z)\sqrt{\mu_{d+1}(x,z)}\) 比较，后者总量至多一。对数比的真律期望 \(k_d\ge0\)，且 \(2k_d=L_d-L_{d+1}\)，其中 \(L_d=E_{\mu_d}\log(K_d/K_{N-d})\)。\(L_{N/2}=0\)。令 \(\pi(x)=K_N(x,x)/Z(R)\)。由核的正性和 Jensen，\(E_{\mu_l}\log(K_l/\sqrt{\pi(x)\pi(y)})\le L(R/4)\)。同式换 \(K_{N-l}\) 后两个左端之和为端片互信息加 \(L(R)\)，故 \(\sum_{d=l}^{N/2-1} k_d\le L(t)\)。
* 相邻损失。令 \(J_0=2-T_x-T_y\)，这里 \(T_x,T_y\) 各只作用于一个端片。移动端对应的 \(1-T\) 在相邻试态上取平均，至多为一减相邻转移内积，因为 \(T\ge0\)。该内积是三片比较密度乘 \(\prod_i\cos(\varepsilon(f_i-f'_i))\) 的积分。Jensen 和 \(E_\Pi(f_i-f'_i)^2=2(1-\sqrt{D'/D})\le \log(D/D')\) 给两方向合计
\[
 \overline{\operatorname{Tr}(\sigma J_0)}
 \le 2L(t)/n+\tfrac12 M\varepsilon^2\sec^2(2B\varepsilon)
                                  (1/p+1/n)\log(1/q).
\]
两个背景项都先沿较长的 \(v\) 方向求和，故分母皆为 \(n\)。
* 熵上端。在 \(\sigma\) 的非零本征向量上用 Gibbs 不等式及指数 Jensen。在 \(J_0\le\zeta\) 的谱上用 \(1-\lambda\ge-(1-\zeta)\log\lambda\) 比较，两片热迹上端为 \(Z(t)^2\)。其余谱用有限秩上端 \(2^M e^{-\Lambda\zeta}\)。于是 \(S(\sigma)\le\Lambda\operatorname{Tr}(\sigma J_0)+\log[Z(t)^2+2^M e^{-\Lambda\zeta}]\)，从而得到 (20)。没有使用无穷维的 \({\rm Tr}\exp(-\Lambda J_0)\) 有限。

## 4. 不同时长和幂的次序

选 \(\eta<1\) 近于一，\(\zeta>0\) 充分小且 \(A\) 充分大，均固定，使
\[
 g\eta>\frac1{1-\zeta}\left(g_0+\frac{\log(1/q_*)}{2A}\right).
\]
在 (19) 取 \(r=1/4\)，先取足够大的固定 \(\tau\)，再用 [LABELS (14)](LABELS.md) 以足够小的 \(\xi\) 取 \(b_0,\eta_0\)，使得在
\[
                L(s)\le\eta_0 R^2,\qquad
                \mathcal H(R)\le\eta_0 R                      \tag{21}
\]
下所有布局都满足 \(\nu\ge\eta\)。常数可依赖固定词和 \(A\)，尤其允许依赖很小的 \(q\)。条件 (21) 成立时取 \(\varepsilon^2=e^{-gt}\)。因 \(\mathcal I/t\to g\)，(20) 方括号在充分大的固定 \(t_0\le t\le R/4\) 上至少为常数乘 \(t\)。实际上成本除以 \(t\) 等于
\[
 \frac{\sec^2(2B\varepsilon)}{2(1-\zeta)}
       \left(\frac1A+\frac1{R/4-A}\right)\log(1/q).
\]
右边 \(2+2\Lambda/n\) 有统一上端。固定 \(R\) 后 \(M\le C R^3\)，故最后的秩尾在该时距区间上一致趋零。可以要求它小于主项一半，因为每个固定 \(R\) 的 \(t e^{-gt}\) 在该紧区间上有严格正的最小值。于是
\[
     L(t)\ \ge\ c\,\frac{R^3}{1+s}\,t\,e^{-g t},
          \qquad t_0\le t\le R/4,\quad 0<s\le R/4                \tag{22}
\]
只要 (21) 成立。\(s\) 是面间隔，\(t\) 是所检热迹，可以不同。

现在取 \(s=t\)。假设 \(\mathcal H(R)\le\eta_0R\)。若 \(L(t)>\eta_0 R^2\) 则 (16) 已有。否则由 (22) 得到 (16)。去掉形状假设时，若 \(\mathcal H(R)>\eta_0R\)，则 (5) 直接给 \(L(t)>\eta_0R/2\)，所以 (15) 始终成立。低于 \(t_0\) 的时刻用单调性。对于 \(R/4<t\le R/2\)，直接用[第 54 轮原证明 (8)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)的小尾项，此时 \(R e^{-g t/3}<1\)。仅应用 (17) 时不需要这一段。

**分开两个尺度。** 若在同一提取有 \(\mathcal H(R)=o(R)\)，并有 \(s=R^{\lambda+o(1)}\le R/4,\ 0\le\lambda\le1\) 满足 \(L(s)=o(R^2)\)，则在 \(t\sim C\log R\) 上 (22) 允许 \(\delta<3-\lambda\)，给 \((3-\lambda-\delta)/C\)。例如 \(s=\log^2 R\) 时即使 \(\delta\ge2\) 也能用这一额外条件，不能从 \(t\) 处的较大上端自动推出 \(s\) 处的较小上端。

完整物理结论仍取决于原构造输入、(21) 或相应短圆上端。固定盒算术检验没有提供这些原族假设。
