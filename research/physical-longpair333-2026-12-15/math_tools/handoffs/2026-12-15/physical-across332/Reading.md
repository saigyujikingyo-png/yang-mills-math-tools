# 保持原次根条件的压强读法

2026-12-31。沿 [审计 §1](Compare.md) 和 [Transfer §§2、6](Transfer.md) 的全部同史、峰列、普通表、实际四体积减法、三整数、平台、正谱、有限菜单及限序。在普通前 \(K\) 份的读法中，[Visible (V7)](Visible.md) 已给 \(O(YH)\) 次读数的结论。这里另给 \(O(Y)\) 次的改进，并把两档精度同时传给压强读法。下述压强推导只用 (T10) 的**原**次根起点。所有读数仍需指数精度。

## 1　统一的次数预算

固定 \(A>1\)，\(H=\log Y\)。写 \(a=A(1),\ b=P_{\rm unit}(\infty,\infty,1,1)\)，
\[
 B(u)=A(u)-bu,\quad \Delta=a-b,\quad
 d_i(u)=au-\mu_i(u),\quad w_i(u)=A(u)-\mu_i(u).
\]
记 \(d_*=\inf_{k_i\ne0}d_i(Y)\)，\(w_*=\inf_{k_i\ne0}w_i(Y)\)。空集取正无穷。选 \(E>4A+100\)，再取固定整数 \(D\) 满足 (T2) 在 \(2A\) 的要求。令 \(q>D\) 为充分大的固定整数，使 (V1) 在能窗 \(2A\) 对该 \(q\) 适用。\(q\) 可大于 \(D+1\)，所以无需倒过来加严与 \(D\) 相关的原次根起点条件。

取充分小的固定 \(\kappa>0\)，置
\[
 s=\kappa Y,\qquad \lceil s\rceil\le n\le\lfloor sH\rfloor,\qquad
 N=\lfloor n/2\rfloor,\qquad t_j=s(1+j/n),\quad 0\le j\le n .
\]
定义 \(T_N(2x-1)^2=\sum_{j=0}^n f_j x^j\)，不足次数填零。用 [#328 Omni §5.1](../physical-omni328/Omni.md) 的
\[
 R_t(Y)=\sum_{i\le K}e^{-Yd_i(t)}
           -\sum_{i\le K}e^{-(Y/D)d_i(Dt)},\qquad
 S(z)=\sum_{j=0}^n f_j e^{zt_j}R_{t_j}(Y).
\]
以 \(\Gamma=\inf(\{z\in[0,AH]:S(z)\ge Y^{A+1}\}\cup\{AH\})\) 读普通表。则
\[
 \boxed{\quad 0\le\Gamma-\min(d_*,AH)\le C_A\,H^2/(sn).\quad}     \tag{P1}
\]

压强读法沿 (T10) 另假定
\[
 Y\Delta\le AH,\qquad w_2(s_0)\ge\rho>0,\qquad
 s_0=\lambda_0Y/H,\qquad
 0<\lambda_0<\min\!\left\{\frac1{12D^2},
                       \frac{\rho}{8D^2(2A+\log9)}\right\}.         \tag{P2}
\]
在此情形 \(\kappa\) 还可依赖 \(\rho,\lambda_0\)。记
\[
 S_B(z)=\sum_{j=0}^n f_j e^{zt_j}
         \left(e^{YB(t_j)}-e^{(Y/D)B(Dt_j)}\right),\qquad
 \Gamma_B=\inf(\{z\in[0,AH]:S_B(z)\ge Y^{2A+1}\}\cup\{AH\}).
\]
则
\[
 \boxed{\quad|\Gamma_B-\min(w_*,AH)|\le C_{A,\lambda_0,\rho}\,H^2/(sn).\quad}
                                                                        \tag{P3}
\]

| 次数 \(n\) | 所需读数对的数量 | (P1)、(P3) 的误差阶 |
|---|---|---|
| \(\lceil s\rceil\) | \(O(Y)\) | \(H^2/Y^2\) |
| \(\lfloor sH\rfloor\) | \(O(YH)\) | \(H/Y^2\) |

第一档改进 (T8)、(T10) 的 \(H^3/Y^2\)。第二档 (P1) 对应 (V7)。\(\kappa\) 固定后误差常数允许依赖它。阈值读数不要求单调。

## 2　从一只固定模数读出最低纵根

取 \(\kappa\le\min(1/(2D^2q),c/(4DE))\)，其中 \(c>0\) 取自 [#326 Twist (16)](../physical-diaglaw326/Twist.md)。在同一批 \(t_j\in[s,2s]\)，沿 (C7) 取 \(\omega=0\)，两个无缝量换轴为热时 \(Y,Y/D\)，再截前 \(K\) 份。截断误差
\[
 Ce^{-cY\log t_j}+Ce^{-(cY/D)\log(Dt_j)}
       \le C'Y^{-Es}
\]
由 \(\log s\ge H/2\) 给出。于是
\[
 R_{t_j}(Y)=\sum_{k_i\ne0}c_i e^{-t_jd_i(Y)}+O(Y^{-Es}),
               \qquad c_i=1-\cos(2\pi k_i/q).
\]
\(R_{t_j}\) 本身与 \(q\) 无关，此处只用一只固定模数证明其判别力。对 \(0\le z\le2AH\) 有
\[
 S(z)=\sum_{k_i\ne0}c_i\,e^{s(z-d_i)}
     T_N\!\left(2e^{(s/n)(z-d_i)}-1\right)^2 + O(Y^{-20s}).        \tag{P4}
\]
确实误差至多 \(C9^nY^{4As-Es}\)。即使 \(n\asymp s\)，也只在 \(z\le d_*\) 的小节点一侧需要把多项式在 \([0,1]\) 上控制，未把所有节点事先假定有固定上界。

对 \(B_0=A\) 或 \(2A\)，在 \(0\le z\le B_0H\) 中有以下判据。
* \(z\le d_*\) 时正和至多 \(2e^z\sum_{k_i\ne0}e^{-d_i}\ll Y^{B_0}\)，故 \(S(z)<Y^{B_0+1}\)。
* \(z\ge d_*+C H^2/(sn)\) 时，\(S(z)\ge Y^{B_0+1}\)，其中 \(C\) 固定充分大。确实 \(d_*\le2AH\) 时由一时可和取到该根，所在横行最低非平凡值 \(f(Y)\le d_*\)。由 (V1) 存在 \(q\nmid k_i\) 的一份 \(d_i\le d_*+C_q H/Y^2\)，\(c_i\ge8/q^2\)。因 \(n\le sH\)，\(H^2/(sn)\ge H/(\kappa^2Y^2)\)。增大 \(C\) 后该份节点至少 \(1+(C/2) H^2/n^2\)，且 \(H/n\to0\)。由 \(N\ge n/3\)，有 \(T_N\ge\frac12\exp(\sqrt C\,H/3)\) 于该份，已经足够。其余项非负。

两判据和端点 \(AH\) 给 (P1)。同一论证在原 (T8) 的 \(s=\lambda Y/H,\ n=\lfloor sH\rfloor\) 也可用，得到原误差 \(O_{A,\lambda}(H^3/Y^2)\)，可直接沿用其最小公倍数证明以免依赖 (V1)。

## 3　用两次幂和传递次根下界

仅依 [#85 ROOTS (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 从 \(s_0\) 放长到 \(v\asymp Y\)，下界会缩小到 \(1/H\) 阶。此处改用 [审计 (C6)](Compare.md) 的换基，允许两边长相差 \(H\) 阶。令 \(v\) 取遍 \(s\le v\le2Ds\)。晚层有 \(s_0\le v,\ \log s_0\ge H/2\)。令
\[
 X_i=e^{-v d_i(s_0)},\qquad Z_i=e^{-s_0d_i(v)}\qquad(i\le K).
\]
对于 \(l=1,2\) 均有
\[
 |p_l(X)-p_l(Z)|\le C e^{-c_2 s_0H}.                              \tag{P5}
\]
这里的四项指数分别含 \(s_0\log(lv),v\log(ls_0),lv\log s_0,ls_0\log v\)，都至少 \(s_0H/2\)。取 \(c_2=c/2\) 即可。两个幂次的几何都合法，即使 \(K=1\) 也可读两次幂。

取 \(\kappa\) 还满足 \(2D\rho\kappa\le c_2\lambda_0\)。若 \(K\ge2\)，由 (P2) 及 \(d_1(s_0)\ge0\) 得 \(X_i\le e^{-\rho v}\) 于 \(i\ge2\)，从而
\[
  Z_2^2\le Z_1Z_2\le e_2(Z)
       =e_2(X)+O_K(e^{-c_2s_0H})
       \le C_K e^{-\rho v}.                                       \tag{P6}
\]
中间只用 \(2e_2=p_1^2-p_2\) 和 \(p_1\le K\)。所以
\[
  d_2(v)\ge \frac{\rho v}{2s_0}-\frac{\log C_K}{2s_0},\qquad
  w_2(v)=d_2(v)-\Delta v+B(v)\ge\frac{\rho v}{3s_0}                \tag{P7}
\]
于晚层一致成立，因 \(s_0\Delta\le A\lambda_0<\rho/16,\ B(v)\ge0\)。第二份缺位时按无穷解释。\(K=1\) 时截断内只有首根，后续误差为零，无需 (P7)。

对 \(t=t_j\)，两处 \(v=t,Dt\) 均在所用段中。由 [#85 PRESSURE (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 有 \(0\le B(v)\le\Delta/v\)，故 \(YB(v)=o(1)\)。逐项恢复真归首能量得
\[
 e^{Y\Delta t}R_t(Y)
 =e^{YB(t)}-e^{(Y/D)B(Dt)}
                +O_K(e^{-\rho Yt/(3s_0)}).
\]
注意较长空间处 \(Dt\) 和较短热时 \(Y/D\) 的 \(D\) 正好抵消。乘 \(f_j e^{zt_j}\) 合计，对 \(0\le z\le AH\)
\[
 |S_B(z)-S(z+Y\Delta)|
 \le C_K \exp\{-(\rho/(3\lambda_0)-2A-\log9)sH\}=o(1),           \tag{P8}
\]
由 (P2) 余量严格为正。这一步只把截断内次根舍掉，截断外的费用已在 (P4) 支付。

现用 (P4) 的 \(B_0=2A\) 两判据，因 \(0\le z+Y\Delta\le 2AH\)。判别阈值为 \(d_*-Y\Delta=w_*-B(Y)\)。先把阈值投影至 \([0,AH]\)，即使为负、越过上端或没有有限纵根，两判据都给误差 \(O(H^2/(sn))\)。再用 \(B(Y)\le\Delta/Y\le AH/Y^2\)，得到 (P3)。这项提升使用同一张普通表上 (P5) 的两次幂和，不需要假设 \(w_2(\kappa Y)\) 已有对数下界，也未假定任何指数读数可用无速率的渐近主项替代。
