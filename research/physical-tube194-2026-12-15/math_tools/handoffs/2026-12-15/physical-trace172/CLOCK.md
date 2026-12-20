# 时间反向的两种补充及其条件

2026-12-17。TT63–68。沿 [TT21](PHASE.md)、[TT44](CUBE.md)、[TT61](LAYER.md)。实际核均为固定两份的原（29）。下文的时间是辅助更新，\(Y=\beta S,\ V=L^4,\ d_*=\beta^{-3/2}\)。

## 1　短时盒内更新可以使用更大的盒

在 TT45 直接令 \(s=0\)。支撑方向至多 \(C r^4\) 个，故
\(\|f^\top W\|^2\le C r^4\sum_i\|f_iW_i\|^2\le C r^4 Q\)。
TT27–31 的证明给出对所有 \(r\le L/16\)、\(t>0\) 成立的
\[
 p_{D_0}(t;h)\le C p_h(1)+
           C(1+t r^4/V+t r^2/k)\,\mathcal D_k(v).                \tag{TT63}
\]
故在 \(t=r^2\)，\(r\le C_0 L^{2/3}\)，实际 \(k\ge r^4\)，只需常系数。若能在给定读数上从 \(p_{D_0}(r^2;h)\) 回到真条件方差的固定比例，也只需这段时间。未假设该有效扩散时间对任意外场成立。对全平移不变 \(h\) 和 \(v=h(U_1)\) 仍可吸收首项。

**另用 DA1 时，TT48 的盒宽。** 记
\(\lambda_\beta=(1+\log\beta)^{C_{\rm DA}}/\beta^2\)。以 [DA1](../physical-audit149/README.md) 在无源普通圆的逐裸斜率为附加输入，TT48 中的 \(r\) 可扩至
\[
                   r\le c_2\sqrt L\,\lambda_\beta^{-1/4}.        \tag{TT64}
\]
证明只需处理 \(r\gtrsim\sqrt L\)。选一只边长 \(q\asymp r\) 的点盒，包含全部可能活动的 \(D_0^{+4}\) 与固定邻层。取 \(Y_B\) 为**整只点盒内部的全部面价**乘 \(\beta\)，故仍有 \((f-DY_B)^\top W=0\)。给定点盒外边后，盒内真条件律与边长 \(q\) 的周期律比较。用所有内部正边作共同变量，对缺少的绕回边添独立 Haar。两种总作用中依赖共同变量的内部面完全相同，跨壁项及周期补面共至多 \(C q^3\) 张，故归一密度比至多 \(e^{C\beta q^3}\)。周期作用 \(Y_q\) 与 \(Y_B\) 差至多 \(C\beta q^3=o(L^2)\)。

令 \(y_q=q^4(9/2+c_{\rm vac}/\beta)\)。用 [RT38](../physical-return171/TIME.md) 在周期 \(q\) 的版本，或直接在同一 \(q\) 积分 DA1 的斜率，\(|z|\le1/4\) 时
\(\log E_q e^{z(Y_q-y_q)}\le C q^4(z^2+\lambda_\beta |z|)\)。
把 \(c_2\) 取得充分小，可使 \(q^4\lambda_\beta\le c L^2\) 中的 \(c\) 任意小。于是
\[
 \Pr_\rho(|Y_B-y_q|>\sqrt B)
  \le 2e^{C\beta q^3-c' L^4/q^4}\le e^{-c''L^4/q^4},
                       \qquad B=V/256.                           \tag{TT65}
\]
这里从 \(r\gtrsim\sqrt L\) 开始，固定比的下端若较小，用指数矩允许的最大固定倾斜，常数可依这个固定比。因 \(\beta q^7/L^4=o(1)\)，尾仍吸收 \(e^{C_3\beta r^3}\)。在 TT46 改用 \(s=\sqrt B\vartheta((Y_B-y_q)/\sqrt B)\) 即得，TT48 的最后余项相应换成 \(C e^{-c L^4/r^4}\)。此项不对 DA1 的斜率误差再次求导。

## 2　两端窄，允许中途走宽

仍以 \(m=m_A\) 为首个单份改号时刻。对真扩散路径 \(U_{[0,m]}\)，取固定 \(R_0\ge1\)，及 \(R\ge R_0\)，记
\[
 \nu_m(R_0,R)=\Pr\left(A_0\ne A_m,\quad
           |Y_m-Y_0|\le R_0\sqrt V,\quad
           \sup_{0\le u\le m}|Y_u-Y_0|\le R\sqrt V\right).
\]
若 \(R^2\le C_0\sqrt\beta L^3\)，则有
\[
 k\ge m(1+L^2d_*) e^{C R^2}
 \quad\Longrightarrow\quad
 1-\Gamma_k\ge c_{R_0}\nu_m(R_0,R)-O_{R_0}(1/X)-C\epsilon .       \tag{TT66}
\]
关键在 \(c_{R_0}\) 不依赖中途的 \(R\)。在 RT107 中依 \(Y_0\) 分组，两个端点都距所选中心至多 \((16R_0+1)\sqrt B\)，所以比较 \(h-g_j\) 只付 \(C_{R_0}\)。只有 RT105 的导数项需要整带，付 \(e^{C R^2}\)，这里 \(R\sqrt B=o(B)\)。因此把 \(g_j\) 取为 \((I+tH_j)^{-1}h\)，\(t=m e^{C R^2}\)，得到 \(\nu_m\le C_{R_0}(\mathcal B_t+p_h(1))+Ce^{-cB}\)。用 TT61，选择大于所需的固定指数常数。因 \(m\gg L^2\)，多出的 \(L^2\) 可吸收。若需的 \(R^2\) 比该面积档更大，可直接用 [RT83–95](../physical-return171/SMOOTH.md) 的无条件时间上端。

## 3　只由原总作用的矩决定的另一档

若另有某个确定中心 \(y_0\) 使 \(z=(Y-y_0)/\sqrt V\) 在原史紧，则可选固定 \(R_0\) 令 \(\Pr(|z|>R_0)\le c_0\)。这里要求 \(c_0\) 充分小。若 \(R\ge R_0\)，\(R^2\le C_0\sqrt\beta L^3\)，且
\[
             m d_*\Pr(|z|>R)\le c_0 R^2 ,
 \quad\text{则}\quad
 k\ge m(1+L^2 d_*) e^{C R^2}
        \ \Longrightarrow\ 1-\Gamma_k\ge c_{R_0}>0 .             \tag{TT67}
\]
这里不再要求测极大路径。以 [RT97](../physical-return171/WIDTH.md) 的截断 \(W'=\tau(z/R)W_m\)，密度参数 \(s=Y-y_0\) 在支撑上一字不改。由 SH34 和紧性，\(|y_0|\le C V\)，故 RT17 在充分大的格上成立。各阶截断导数仍有固定上端。按 [RT20–22](../physical-return171/RETURN.md)，将散度分为
\[
 q={\bf1}_{|z|\le R_0}\tau\delta W_m,\qquad
 b= {\bf1}_{|z|>R_0}\tau\delta W_m-(D\tau)^\top W_m .
\]
\(m E\Omega|q|^2\le C_{R_0}\)，另有
\[
 \sqrt m E|b|\le 2\Pr(|z|>R_0)
     + C\,\sqrt{m d_*\Pr(|z|>R)}/R
\]
由 TT21 的零频。\(\sqrt m\langle h,\delta W'\rangle\) 偏离 \(Q_m\) 亦至多同阶。其余 \(\mathcal N(W')+\mathcal G(W')\le C e^{C R^2}(1+L^2 d_*)\) 用 TT21 非零频，\(\tau\) 对所有行相同。在 RT21–22 取实际 \(k\) 后将分子、分母都乘 \(m/k\)，即可用上述 \(k\) 支付。\(Q_m\ge1/8-o(1)\)，固定 \(c_0\) 充分小得 TT67。

特别若 \(E|z|^p\le C_p\) 对某一固定 \(p>0\) 一致成立，\(R^2=C_p'(1+m d_*)^{2/(p+2)}\) 已够。再与 RT83–95 择小可写成
\[
  k\ge m(1+L^2d_*)\exp\{C_p''\min(\sqrt\beta L^3,
                    (1+m d_*)^{2/(p+2)})\}
            \quad\Longrightarrow\quad 1-\Gamma_k\ge c_p>0 .       \tag{TT68}
\]
方差档为 \(p=2\)，指数可用 \(C(1+\sqrt{m/\beta^{3/2}})\)。若补充 \(\Pr(|z|>r)\le C e^{-cr^2}\) 至 \(c'\sqrt V\)，则 \(R^2=C''\log(e+m d_*)\) 足够，得到多项式时长。未从 DA1、SH34 或普通 S1 推出指定裸点上的这些额外紧性或矩假设。
