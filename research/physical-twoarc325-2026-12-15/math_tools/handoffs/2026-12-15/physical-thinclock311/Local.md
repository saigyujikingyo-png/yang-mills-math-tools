# 分开点规范数和按实际树路求和

2026-12-30。此页接 #306 的 `Trace.md`、`Log.md`，沿用其几何、原律、固定横距和预定性假设。相同结论还允许
\[
 \boxed{\quad \frac{n_0}{\beta^{1/16}(\log\beta)^{7/16}}\longrightarrow\infty,
                    \qquad N\to\infty.\quad}                  \tag{V1}
\]
例如 \(n_0\ge c\beta^{1/16}\sqrt{\log\beta}\) 足够。下面只用 Z2–6 对实际中心的版本。先设 \(N\ge\beta\)，记 \(H=\log\beta\)。

## 1　点规中两个范数的比例

T6–11 用固定投影，G15 只在最初将实际好场送进截面时出现，此时中心 \(U^0\) 是面阈值 \(e\) 的实际好场。因此 Z2–6 只要求 \(e r^2 H=o(1)\)。截面内的谱界、均值和固定投影用 T3、G11、G20 和 H16，仍只要 \(e_1r^2=o(1)\)、\(dr=o(1)\) 及 T6–11 的费用条件。令 \(d_0=Cer\)。从 Chart 的 \(a^0\) 按 G §4.1 解
\[
 h=-\mathcal L_{U^0}(a^0+N(h)),\qquad
 \|h\|_* =r^{-1}\|h\|_\infty+H^{-1}\|D_0h\|_\infty .
\]
由 Z6，右端的线性算子从边最大模到 \(*\) 范数一致有界。在 \(\|h\|_*,\|k\|_*\le Kd_0\) 时，G 的逐边乘积差界给
\[
 \|N(h)\|_\infty\le C_K r H d_0^2,\qquad
 \|N(h)-N(k)\|_\infty\le C_K r H d_0\|h-k\|_* .
\]
第一因子用 \(\|h\|_\infty+d_0\le C_K r d_0\)，第二因子用 \(\|D_0h\|_\infty+d_0\le C_K H d_0\)，取差时依次替换。先取固定大 \(K\)，因 \(Hr d_0=o(1)\)，该球自映收缩。得到 \(\|a\|_\infty\le C H d_0\)，故 T5 只需
\[
 Hd_0=o(d),\quad Hr d_0=o(1),\quad dr=o(1),\quad
                 d^2+e=o(e_1),\quad e_1r^2=o(1).                \tag{V2}
\]
其中 \(Hrd=o(1)\) 未在固定投影证明中使用。低点规轨道换元要求的一致内区余量由 V2 保留。

## 2　E21 的两处对数

设 \(g\) 在 \(1+|z(g)|_\infty\le C t\)，\(1\le t\le C R\)。E14 中一条坐标树路只长 \(Ct\)。对任一横向直段，在本轴的每个提升重复之和沿原周期合并后，每个原余数至多出现 \(C(1+t/n)\) 次。等价地，若该轴周期为 \(M\)，则
\[
 \sum_{x\in I}\sum_{k\in\mathbb Z}
      (1+|x+kM|+d)^{-3}\le C(1+t/n)(1+d)^{-2},
             \qquad |I|\le Ct ,
\]
这里 \(I\) 为连续整数段。其余两条横轴在原支撑 \(O(R)\) 内的平移和按 E14 给 \(C(1+n^{-2}\log(2+R))\le C'\)。时间直段仍用 \(C(1+n^{-2}(1+R/n))\le C'\)。由 E12，\(P_{z,u}-I\) 的每个固定阶范数至多 \(C_p R/s\)。故 E15 在此局部仍有
\[
 |\lambda_{0,g}|+\|\Lambda_{0,g}\|\le C(1+t/n),\quad
 \|\Lambda_{0,g}-\lambda_{0,g}I\|_{L^p}
                    \le C_p(1+t/n)R/s.                         \tag{V3}
\]
换框本身仍按全支撑 \(R\) 收费，仅把经过的树边数按 \(t\) 计算。

E21 第 1、2 组导数中，系数 \(\sum |du_1|r_p\)、\(\sum |u_1|\) 在每个 \(r_p\asymp t\) 的二幂壳均至多常数。E19 的 \(\mu\) 在全域统一，故原误差 \(C Q(\mu+R/s)\log(2R)\) 可替换成
\[
 C(\mu+R/s)\sum_{t\le C R\ {\rm dyadic}}(1+t/n)
 \le C'(\mu+R/s)(\log(2+R)+R/n)\le C'' Q(\mu+R/s) .          \tag{V4}
\]
末步用下列尺度的 \(R/n\) 按正幂增长。E21 第 3 组照 T14，换框误差依旧 \(O(\mu+R/s)\)。E16–17 固定邻域的 \(n^{-3}\log R\) 仍按负幂趋零。E20 中固定邻域树路有限，\(R/s\) 不乘 \(Q\)，也按负幂趋零。由此 E3 中三项主费用均无需额外对数。

## 3　尺度

令
\[
 U=\min\left(H,\frac{n_0}{\beta^{1/16}H^{7/16}}\right),\qquad
 n=\lfloor\beta^{1/16}H^{7/16} U\rfloor,\qquad
 \varepsilon=\beta^{-1/2}.
\]
则 \(U\to\infty\)，\(n\le n_0\)，且 \(U\) 不超过对数。取
\[
 \begin{aligned}
 r&=D=\beta^{1/4}H^{-3/4}U^{-1},\quad
 s=\beta^{1/4}H^{-7/4}U^{-2},\quad
 R=\beta^{5/32}H^{-21/32}U^{-1},\\
 e&=\varepsilon H^{1/2}U^{1/4},\quad
 e_1=\varepsilon H^{3/2}U,\quad
 d=\varepsilon r H^{3/2}U^{1/2},\quad
 \alpha=\sqrt{B/\beta}H^{1/2}U^{1/4}.
 \end{aligned}                                                   \tag{V5}
\]
取整只影响常数。\(B,J\) 按 T2。V2 中 \(Hd_0/d,Hr d_0,dr,d^2/e_1,e/e_1,e_1r^2\) 依次至多常数乘
\[
 U^{-1/4},\quad U^{-7/4},\quad U^{-3/2},\quad
 U^{-2},\quad H^{-1}U^{-3/4},\quad U^{-1}.
\]
另有 \(Br^2/\beta\lesssim H^{-2}U^{-4}\) 和 \(r\alpha\lesssim H^{-1/2}U^{-7/4}\)。T11 和平坦分母均允许每顶点 \(CH/v\) 的费用。各项除以这份费用后，有
\[
 \begin{aligned}
 ve_1^2J/H&\lesssim U^{-2},\qquad
 v(B\alpha^2+\beta\alpha^4+B^2/\beta)/H\lesssim U^{-3},\\
 vd^2 B J/(\beta H)&\lesssim H^{-2}U^{-7},\qquad
 vB^2 d^4 r^4/(\beta H)\lesssim H^{-2}U^{-10}.
 \end{aligned}
\]
直接用 \(B\lesssim H r^2\)、\(v B^2\lesssim H^2r^4\)。平坦高斯尾及坏面尾均至多 \(C\exp(-c H U^{1/2})\)，足以支付多项式并集。\(e_1s^2 H, sd,Dse\) 分别为 \(H^{-1}U^{-3},H^{-1}U^{-5/2},H^{-2}U^{-11/4}\)。盒间和开壁费用照 T12 后的估计。HT10 和 DA53 用 \(r/s=D/s=HU\)，故单列坏角尾上端 \(C\exp(-c HU^{1/2})\)，T13 的固定矩结论不变。

最后 V4 使 E3 除以 \(\varepsilon\) 的三项主费用至多
\[
 T^2/(R\varepsilon)\lesssim U^{-1},\qquad
 1/(s n^4\varepsilon)\lesssim U^{-2},\qquad
 QR/s\lesssim U^{-1}.                                        \tag{V6}
\]
\(E7\)、\(E9\)、\(E14\)、\(E19\)–\(E25\) 中余项的 \(\beta\) 幂次仍是 Z8 后的严格负数。\(U\le H\) 足以保持这些余量。于是 E3 为 \(O_p(\varepsilon/U)\)，Support §3–4 只用 \(U\to\infty\)。\(N/\beta\) 有界仍按原固定段证明。V1 得证。

**边界和检查。** 在 \(n_0\asymp\beta^{1/16}H^{7/16}\) 时 V6 的中间项已缺少余量。更一般地，若坚持 \(e\gtrsim\beta^{-1/2}\sqrt H\)、\(Hr d_0=o(1)\)、\(r/s\gtrsim H\)，则 \(s=o(\beta^{1/4}H^{-7/4})\)，此时不能再用 E17 的绝对值预算。由本目录运行 `python3 -IB local_check.py`，以有理数核 V2、V5–6，并枚举有限区间和移格重数。脚本不检验 Wilson 积分。
