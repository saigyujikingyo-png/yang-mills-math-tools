# 真号的改号路径必须怎样穿过作用层

2026-12-17。RT104–112。沿 [BT1–11](../physical-bath171/PIN.md)、[RT96–103](WIDTH.md)。取 \(k=1,\ N=n-1\)，原同名整色，\(v=Jh,\ h=e_A\)。用 \(Y=\beta S,\ B=NV/256\)，\(U_s\) 是从单份原律 \(\rho\) 起步、生成元 \(-H_0\) 的连续平稳扩散，**没有**给它加层权。其首末改号概率为 \(p(m)\)。给定 \(R\ge1\)，记
\[
 \eta_{m,N}(R)=
 \Pr_\rho\left\{A(U_0)\ne A(U_m),\
       \sup_{0\le s\le m}|Y(U_s)-Y(U_0)|\le R\sqrt{NV}\right\}.
 \tag{RT104}
\]
这里只对改号路径收费，带宽相对于本次的起点，无须所有起点都靠近同一个绝对中心。

## 1　原路径的局部平方差

设 \(\mathcal I\) 是作用量的开区间，\(\mathcal E\) 是整段 \(U_{[0,m]}\) 的 \(Y\) 均在 \(\mathcal I\) 中的事件。对任意光滑向量列 \(g\)，有
\[
 E\,1_{\mathcal E}|g(U_m)-g(U_0)|^2
            \le 2m E_\rho 1_{\{Y\in\mathcal I\}} |Dg|^2 .
 \tag{RT105}
\]
证明写出正向鞅
\[
 M_t=g(U_t)-g(U_0)+\int_0^t H_0g(U_s)\,ds ,
\]
其各分量二次变差之和为 \(2\int_0^t|Dg|^2(U_s)\,ds\)，由生成元的乘积公式直接得到。平稳可逆性给反向鞅 \(\widehat M_t\)，对 \(U_{m-t}\) 用同一公式。终点差恰为 \((M_m-\widehat M_m)/2\)。两只鞅各在自己方向的首次离开 \(\mathcal I\) 时停止，若起点已在外就立刻停。在 \(\mathcal E\) 内，终点差不受影响。在全空间上，两只停止鞅末端的均方用鞅等距，分别至多 \(2m E_\rho 1_{\{Y\in\mathcal I\}}|Dg|^2\)。平方三角得 RT105。这里没有在噪声积分中插入预知未来的事件。对能量型域中任意 \(g\) 由光滑逼近延拓，首末两边缘都是 \(\rho\)。

## 2　分层费用至少看见带内改号

令 \(w_j,Z_j,\mu_j,H_j\) 按 BT1–2。置
\[
 R_t(x)=tx/(1+tx),\quad
 q_j(t)=\langle h,R_t(H_j)h\rangle_{\mu_j},\quad
 Q_j(t)=\langle h,e^{-H_j}R_t(H_j)h\rangle_{\mu_j},\quad
 \mathcal B_t=\sum_j Z_j Q_j(t).
\]
下面结论对原 \(m=m_A\) 可直接使用，常数与 \(N\) 无关。任意固定 \(R\)，充分晚时
\[
 \boxed{\qquad
 \eta_{m,N}(R)\le C_R[\mathcal B_m+p(1)]+Ce^{-cB}.
 \qquad}                                                         \tag{RT106}
\]
先舍 \(Y(U_0)>A_0 B-\sqrt B\)，其概率 \(\le Ce^{-cB}\) 由 SH34 及 BT3。余下路径以离起点 \(Y(U_0)\) 最近的中心 \(c_j=j\sqrt B\) 分组，并列取较小者。RT104 计入的路径均在
\(\mathcal I_j=(c_j-(16R+1)\sqrt B,c_j+(16R+1)\sqrt B)\)
内。该带上 \(w_j\ge e^{-\kappa(16R+1)^2}\)，因 \(R\) 固定，\(B\to\infty\)。取 \(g_j=(1+mH_j)^{-1}h\)，对分组内路径的
\[
 |h(U_m)-h(U_0)|^2
 \le3\big(|h-g_j|^2(U_m)+|h-g_j|^2(U_0)
                        +|g_j(U_m)-g_j(U_0)|^2\big)
\]
用两端真律和 RT105，即使组间的 \(\mathcal I_j\) 重叠也无妨。因为左端是改号指示的两倍，求和得
\[
 \eta_{m,N}(R)\le Ce^{-cB}+C_R\sum_j Z_j
      \big(\|h-g_j\|_{\mu_j}^2+m\|Dg_j\|_{\mu_j}^2\big)
 = Ce^{-cB}+C_R\sum_j Z_j q_j(m).                                \tag{RT107}
\]
这里每格内 \(w_j>0\) 光滑，所以 \(g_j\) 在原测度的能量型域内；没有使用统一的全空间密度比。由 \(1-e^{-x}\le 2R_1(x)\)，\(q_j(m)\le Q_j(m)+2q_j(1)\)。在所有 \(q_j(1)\) 的变分上端取同一只 \((1+H_0)^{-1}h\)，BT3 给
\[
 \sum_j Z_j q_j(1)\le C\langle h,R_1(H_0)h\rangle_\rho\le C p(1).
 \tag{RT108}
\]
即 RT106。这一步只动比较用的试验函数，实际的 \(U_s\) 及伙伴均未被重抽。

## 3　回到同名的真实 \(T_n\)

按 BT5 取
\[
 W_j=\sqrt m\,D e^{-H_j}(1+mH_j)^{-1}h,\qquad
 \mathcal G_{\rm lay}=\sum_j Z_j E_{\mu_j}
       \sum_{\theta\ne0}\frac{|\widehat{a(W_j)}(\theta)|^2}{\omega_\theta},
 \quad \omega_\theta=4\sum_\nu\sin^2(\theta_\nu/2).
\]
这里 \(a_x=\sum_{i:x(i)=x}(D_iY)(W_j)_i\) 用**原力**，不要换成 \(D_iY_j\)。在 BT9 第二行保留 RT31 第二行的费用，可得
\[
 \mathcal G_{\rm lay}\le CL^2\mathcal B_m,\qquad
 \mathcal D_m(Jh)\ge
 c\frac{\mathcal B_m^2}{\mathcal B_m+\mathcal G_{\rm lay}/N}
                 -C(1+m)e^{-cB}.                                \tag{RT109}
\]
分母零时分式取零。为核查，\(J h\) 的 BT8 仍成立，储备流只动时间边。BT10–11 取 \(t=m\)。未受导数的 \(F=\nabla\Delta^\dagger a\) 项在 \(U_j=w_j\tau_j W_j\) 上带 \(w_j\tau_j\) 这个**所有粗点相同**的标量。平方权 \(w_j^{-1/4}e^{C s_j^2/B}w_j^2\tau_j^2\le w_j\)，所以 RT31 第二行给 \(C\mathcal G_{\rm lay}/N\)。受导数的项按 RT30 次行，若 \(N=1\) 仍在求整散度后才收余差。其它各项沿 BT9，故
\[
 \mathcal B_m\le C\sqrt{\mathcal D_m}
       \sqrt{\mathcal B_m+\mathcal G_{\rm lay}/N+m e^{-cB}}
       +C(1+\sqrt m)e^{-cB}.
\]
用 \(\mathcal B_m^2/(A+x)\ge\mathcal B_m^2/A-x\) 于 \(A\ge\mathcal B_m\)，再平方吸收得 RT109。粗上端在 \(\mu_j\) 中以 SH12 消去原力，漂移系数 \(1+\psi'\in[3/4,5/4]\) 给同样常数，BT5 支付一次导数。再用 \(\omega_\theta^{-1}\le CL^2\)。

特别地，\(m=m_A,\ p(1)=O(1/X),\ \log m_A=o(V)\)。由 SH6、RT106、109，
\[
 \boxed{\quad
 1-\Gamma_{m_A}^{(n)}
 \ge c_R\,\frac{[\eta_{m_A,N}(R)-O_R(1/X)-O(e^{-cB})]_+^2}
                          {1+\mathcal G_{\rm lay}/N}-o(1).
 \quad}                                                          \tag{RT110}
\]
若 \(N\ge L^2\)，由第一条粗上端，分母可以取常数且方括号可以取一次幂。若只在 \(N=1\) 上有 \(\mathcal G_{\rm lay}=O(1)\)，则原式 (29) 的实际损失趋零将迫使按**条件于改号**的原路径律，
\[
 \frac1{\sqrt V}\sup_{s\le m_A}|Y(U_s)-Y(U_0)|
           \longrightarrow+\infty\quad\text{依概率}.             \tag{RT111}
\]
因为改号概率至少 \(1/4\)。RT111 约束的是整次行程，不要求极大偏移发生在首次改号的一瞬间。高频平衡噪声在长时间段上的极大值本身也可能增长，故这不构成矛盾。RT110 同样给无需分层空间表的版本，只须 \(N\ge L^2\)。\(N=1\) 的结论不依赖另一个核的相对位移。

## 4　起点无须集中

对任意光滑标量 \(F\)，上面两只鞅给
\[
 F(U_t)-F(U_0)=\tfrac12(M_t-\widehat M_m+\widehat M_{m-t}),
 \quad E\sup_{t\le m}|F(U_t)-F(U_0)|^2\le C m E|D F|^2 .
\]
后式按两只鞅分别用二次最大不等式。取 \(F=Y\) 时 \(E|D Y|^2\le C V\)。故 RT104 至少为 \(p(m)-Cm/(R^2 N)\)。在 \(N\ge m_A\) 时足够大的固定 \(R\) 给固定正下端，且 \(N\ge L^2\) 在原史成立。这个复证覆盖固定中央色。

也可按原能谱拆成慢漂移和快波动。任取单份光滑标量 \(F\)，写 \(Z=(Y-F)/\sqrt V\)。对 \(r\ge1\)，
\[
 p(m)-\eta_{m,N}(4r/\sqrt N)
 \le C\left[
 \frac {m E|D F|^2}{V r^2}+
  \Pr(|Z|>r)+\frac m{r^2}E\,1_{\{r<|Z|<2r\}}|D Z|^2\right].
 \tag{RT112}
\]
此式将 RT104 的定义延到任意正半径参数。确实第一项支付 \(F\) 相对起点的最大变化超过 \(r\sqrt V\) 的概率。若 \(|Z_0|\le r\) 而某时刻 \(|Z_t|\ge2r\)，对在 \([-r,r]\) 为零、\(|Z|\ge2r\) 为一、斜率至多 \(C/r\) 的光滑函数套最大不等式。余下路径的变化不超过 \(4r\sqrt V\)。这允许 \(F\) 为 \(Y\) 的低谱投影，或其它标量慢坐标。若找得到 \(F\) 使方括号乘绝对常数后小于 \(1/8\)，\(r\lesssim\sqrt N\)，则 RT110 可用。\(F=E Y\) 的版本回到 [RT100](WIDTH.md) 一类的概率尾要求，\(F\) 非常数时不再要求起点总作用量在某一窄带内。没有把 \(Y\) 的慢投影本身看成额外的精确守恒量。
