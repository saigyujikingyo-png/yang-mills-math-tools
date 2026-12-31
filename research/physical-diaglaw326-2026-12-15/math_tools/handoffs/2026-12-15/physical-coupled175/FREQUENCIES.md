# 端点高斯、重返时长和空间频率的三项诊断

JX57–70。用 [JX1–17](BRIDGE.md) 的 \(m=m_A,\ h=e_A\)，[JX29–44](LIFT.md) 以及 [JX45–56](GATES.md)。所有失配均为真硬号。沿同一子列取极限。设 \(\Pr'\) 为给定首末真失配后的原路径律，因 JX2 分母至少 \(1/4\)。

## 1　真实作用差的任意固定窄窗

取 \(Y_*=Y/\sqrt V,\ \Delta F=F(U_m)-F(U_0)\)。设 \(0<\delta<32\) 固定，
\[
 L_\delta=\mathbf1_{[0,\delta)}(H)Y_*,\qquad
 L_\delta^P=\mathbf1_{[0,\delta)}(H)P(H)Y_*,
 \quad T_\delta^P=P(H)Y_*-L_\delta^P,\qquad
 \sigma^2_{P,\delta}=9\langle P(2\lambda)^2
                            \mathbf1_{2\lambda\ge\delta}\rangle_{\rm B}>0 .
 \tag{JX57}
\]
\(\mathcal H\) 读两端真号和 \(U_{[t_L,m-t_L]}\) 整段，\(t_L\to\infty,\ 2t_L\le m\)。取独立标准正态 \(G\)。对所有模至多一、对最后两个实槽共同 Lipschitz 常数至多一的 Borel 测试 \(\Phi\)，有一致的
\[
 E'\Phi(\mathcal H,\Delta L_\delta,\Delta L_\delta^P,\Delta T_\delta^P)
 =
 E'\Phi(\mathcal H,\Delta L_\delta,\Delta L_\delta^P,\sigma_{P,\delta}G)+o(1).
 \tag{JX58}
\]
可取任一固定 Lipschitz 上端。若同时看有限组 \(P\)，高斯协方差为 \(9\langle P_i(2\lambda)P_j(2\lambda)\mathbf1_{2\lambda\ge\delta}\rangle_{\rm B}\)。不同滤波档一般相关。

**证明。** 由 [JC107–108](../physical-current174/SHARP.md)，对固定、分段连续、至多多项式增长且在零点为 \(O(x)\) 的有限分段乘子 \(F\)，其切点在 \((0,32)\) 且有界区间内有界，则
\[
       E_\rho |F(H)Y_*|^2
           \longrightarrow \tfrac92\langle |F(2\lambda)|^2\rangle_{\rm B}.
 \tag{JX59}
\]
这里约定 \(F(0)=0\)。直接将 \(|F(x)|^2/x\) 对 JC107 的带梯度谱测度积分，高阶矩支付区间外尾。用分割含 \(\delta\) 的阶梯函数 \(P_n\) 在零附近恒一，其余部分一致逼近 \(P\) 于 \([0,32]\)，最上带恒定延展。每次先固定分割。JX59 作用于 \(P-P_n\) 在两段的误差，先令格增长再加密分割，两个末槽的均方误差趋零。原低谱 \(L_\delta\) 不作近似，恰是各低带和。对固定分割按 [JC127](../physical-current174/BANDS.md)，保留最小带和 \(\mathcal H\)，其余带由彼此独立的高斯对替换。在高低两组彼此独立后，将整个低组按 JC127 的边缘误差还原，得到最后一槽独立的结论。高斯方差再按分割收敛，证明 JX58。这里没有断言连续乘子在保留其余实槽时的一致全变差。

对任意 \(a>0\)，因 \(\Delta r=16(\Delta L_\delta^P+\Delta T_\delta^P)\)，平滑夹逼区间指示及独立高斯密度上端给
\[
 \Pr'\{|\Delta r-b|\le a,\ E\}
   =E'\left[\mathbf1_E\,\Phi_{a/16,\sigma_{P,\delta}}
                         (b/16-\Delta L_\delta^P)\right]+o(1),
 \quad
 \Phi_{a,\sigma}(x)=\Pr(|\sigma G-x|\le a).
 \tag{JX60}
\]
\(E,b\) 可为 \((\mathcal H,\Delta L_\delta)\) 的任意事件与实中心，均可逐格选择。先固定过渡宽度后取极限，故不能用此式求收缩到零的窗口。

特别地，下列三件事等价，常数和事件下端可不同。
\[
 \begin{array}{ll}
 {\rm (i)}&\liminf \Pr'\{|\Delta L_\delta|\le D\}>0
                       \quad\text{对某固定 }\delta,D,\\
 {\rm (ii)}&\liminf\Pr'\{|\Delta Y_*|\le a\}>0
                       \quad\text{对每个固定 }a>0,\\
 {\rm (iii)}&\liminf S_D>0
                       \quad\text{对每个固定允许 }P,\ D_0\ge1 .
 \end{array}
 \tag{JX61}
\]
事实上 \(\Delta L_\delta^P-\Delta L_\delta\) 由 JX59 有二矩上端，故 (i) 给 \(\Delta L_\delta^P\) 某固定区间内的正质量。JX60 给任意窄窗，再用 JX6。反向在 \(P=1\) 用 JX6 及 \(\Delta T_\delta^1\) 的二矩上端即得 (i)。同法 (ii) 给每个 \(\delta\) 的 (i)。条件前提是正质量可捕捉，不要求整个分布紧。沿任何正质量子列同样成立。

## 2　真实失配条件下的必要障碍

若 \(1-\Gamma_{m_A}\to0\) 且 JX61 成立，JX30 迫使对每个固定允许 \(P,\ D_0,\epsilon\)
\[
                     \mathcal I_A+\mathcal P_{A,\epsilon}
                                      \longrightarrow+\infty .
 \tag{JX62}
\]
取反向时 \(A\) 是 JX43 之后所定的一个固定指数。下面给出只须检验直方图和条件短段频率的充分条件及不通过时的读法。

* **重返。** 记 \(T_l(b)=\int_I\mathbf1_{|r(U_{m-t})-l|\ge b}dt\)。任取 \(B>A\)，若有固定 \(C\) 使所有 \(b\ge1\) 上
\[
 E\sum_l u_l(U_0)u_l(U_m)\mathbf1_{\{A_0'\ne A_m'\}}\,T_l(b)
                          \le C e^{-B b^2},
 \tag{JX63}
\]
则 \(\mathcal I_A\) 有界。由 JX11，\(\nu([0,\infty))\) 有统一上端，且 \(\nu([b,\infty))\) 至多为左端两倍。分层积分
\[
 \mathcal I_A=\nu([0,\infty))+
           2A\int_0^\infty b\,e^{A b^2}\nu([b,\infty))\,db
 \tag{JX64}
\]
即证。较弱的前提只要求 JX63 对 \(\nu([b,\infty))\) 成立。如果 \(\mathcal I_A\to\infty\)，则对每个 \(B>A\)，存在逐格 \(b_L\to\infty\) 使 \(e^{B b_L^2}\nu([b_L,\infty))\to\infty\)，否则由 JX64 取有界子列矛盾。JX11 强制同样大小的实际返回时长下端。这里取的是绝对辅助时长。JX63 对频繁出现的无关高频噪声会很严，JX10 使用的条件方差可远小于它。

* **空间频率。** 令
\[
 F(q)=\sum_l E_\rho\mathbf1_\Omega e^{A(r-l)^2}
             \sum_{0<\sqrt{\omega_\theta}\le q}|\widehat C_l^{\,a_L}(\theta)|^2.
 \tag{JX65}
\]
由阶梯积分有
\[
 \mathcal P_{A,\epsilon}=\epsilon^{-2}F(\epsilon)
                  +2\int_0^\epsilon q^{-3} F(q)\,dq .
 \tag{JX66}
\]
若 \(F(q)\le C q^{2+\zeta}\) 于 \(0<q\le\epsilon,\ \zeta>0\) 固定，即得统一上端。也可容许 \(F(q)\le Cq^2(1+\log(1/q))^{-1-\zeta}\)。当 JX61 成立而 \(\mathcal I_A\) 有界、损失趋零时，这两种固定上端都必须破坏。更确切地，给定任意固定 \(\epsilon>0\) 时 JX66 必发散。读数是给定中间真场后的协方差平方，不能以其普通均值的平方替换。

* **多次读窗。** JX48 的 \(\mathcal P_{A,\epsilon,R}\) 有 JX65–66 同样的非负频率判据，且无需 JX63。沿 JX62 的反设，若该表对每个固定 \(R\) 都有界，则 [JX55–56](GATES.md) 给出真实长轨的大回退。相位平均也足够。相反，一旦某只 \(R\) 的平均读窗真失配有正下端，且对应空间费用的相位均值有界，就给固定双份实际总损失正下端。

## 3　可把外出持续时间预定为任意固定数

这里说明 JX56 的 \(b\) 何时可以放大。对每个固定 \(T>0\)，**先选**一只固定多项式，允许依赖 \(T\)。取 [JC28](../physical-current174/FILTER.md) 的 \(P_n\)，使
\[
 d_0=2304\langle\lambda P_n(2\lambda)^2\rangle_{\rm B}
                \le C n^{-6}\le c/(A T).
 \tag{JX67}
\]
常数 \(c\) 取小。以下令 \(b=4T\) 或更大固定倍，并相应缩小 \(c\)。输出指数 \(a_*\) 及 JX39 所需的 \(A\) 可以先于 \(n\) 选定。为此在 \(u_l\) 中增加 \(|z|\le\sqrt M\)，掩码中也加 \(|z|\le 2\sqrt M\) 的光滑截断，在 \(|z|\le\sqrt M\) 时取一。JX45 仍成立。由 JC14 在全部确定网点只增加 \(e^{-c_P V}\) 的例外。因 \(Y\le A_0 V\) 及 \(|z|\le 2\sqrt M\)，允许中心范围 \(A_*=256A_0+4\) 对 \(n\) 共同。RT30 所需固定字和输出指数于是共同。JX39 的 \(\eta\)、多项式次数和过渡支撑可依赖 \(n\)。JX9 的短端误差用 \(p_h(4T)\le \lceil4T\rceil p_h(1)\)，对固定 \(T\) 足够。

为使 JX51 对这么长的固定段成立，将**所有输入和输出的指数权**在 \(|r-l|\) 或 \(|y'-l|\) 达到体积平方根的小倍时妥善截断。给出细节，以免把 JC14 的典型梯度误作全局 Lipschitz 常数。选 \(a_*>0\) 后先按 JX31 固定换元及截断。令 \(\vartheta_e(v)=v\) 于 \(|v|\le e\sqrt M\)，梯度绝对值至多一，外侧饱和于 \(\pm2e\sqrt M\)，与 \(v\) 同号，\(|\vartheta_e(v)|\le |v|\)。取输入权
\[
  w_l(U)=\exp\{A\vartheta_e(r-l)^2\}.
 \tag{JX68}
\]
\(e>0\) 依赖固定 \(P\) 与例外指数。输出仍保留 JX36 原权，只把 \(b_0\) 再缩小到远小于 \(e\)。若 \(|r-l|\le e\sqrt M\) 仍用 JX39，若超过此界而 \(\theta_l\) 或其导数非零，则 \(e^{(a_*+1)(y'-l)^2}\le e^{4(a_*+1)b_0^2 M}\)，由 \(w_l\ge e^{A e^2 M}\) 支付，\(j_F\) 留下的高斯裕量照旧吸收多项式。JX40 的端源此处已有 \(\mu_l\) 支撑。故 JX48 对截断权的空间表成立时也对原来的较大空间表成立。这个截断没有作用到真总作用或实际路径上。

在 \(|Dr|^2\le2d_0\) 的好集上，JX17、51 加权分部的指数导数项只需用 \(C d_0 A(t)^2\) 支付，\(C\) 只取决于导数阶数和缩放。坏集由 JC14 有概率 \(\le C_P e^{-c_P V}\)，其上 \(|Dr|\le C_P\sqrt\beta\)。JX51 用到的正阶导数在各段有 \(C_{P,T}\) 的笼统逐场上确界，因 JX50 使用 \(w_i\ge b/3>0\)，其后按 ZR31 的正阶方程到任意固定 \(b\)。JX54 中所需的标量加权 \(P_q\) 估计也只作用于这些有界量。坏集在每次分部的总误差至多
\[
 C_{P,T}(1+V+\beta)^C
             \exp\{16 A e^2 M-c_P V\}.
 \tag{JX69}
\]
选择 \(e\) 足够小，吸收所有 \(O(m\sqrt M)\) 个段和窗，若预留更高输出指数则同时缩小 \(e\)。好集用 \(A'=-C d_0 A^2\) 从 \(4A\) 下降，JX67 正好保证到 \(b\) 仍有 JX51 及标量转移需要的指数。故 JX48、56 对该固定 \(b\) 成立。

因此，对每个固定 \(T\) 及其 \(P_n\)，在 JX61 及对应相位平均空间费用有界的假设下，极小损失迫使对每个固定 \(R>D_0+1\)
\[
 \Pr\left\{\left.
     \min_{\{l:\ u_l(U_0)u_l(U_m)=1\}}
        \int_0^m\mathbf1_{\{|r(U_t)-l|>R\}}dt>T
    \ \right|\ A_0'\ne A_m',\ \text{两端有共同窗}\right\}
                       \longrightarrow1 .
 \tag{JX70}
\]
删去附加 \(|z|\) 截断时只损体积指数。本节由门控证明的量词是任给 \(T\) 后选择固定 \(n\)。没有让 \(n\) 随格增长。[JX92–93](SCALAR.md) 另证固定多项式下此种大外出会由高频噪声自动产生，甚至占总时长的正比例。因此不能把 JX70 本身当作识别小损失的充分证据。JX62、83 保留的条件方差和短段条件协方差才进一步读取了哪些偏离与两端号差有关。

