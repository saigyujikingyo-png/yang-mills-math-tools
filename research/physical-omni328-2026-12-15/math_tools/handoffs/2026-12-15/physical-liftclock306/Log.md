# 对数余量下的短横周期

2026-12-30。沿用 `Trace.md` 的 T2–11、T14，在相同假设下可把 T1 的充分条件进一步换成
\[
 \boxed{\qquad n_0\ge c_0\,\beta^{1/16}\log\beta,\qquad
 N\to\infty,\qquad c_0>0\text{ 固定}.\qquad}                 \tag{Z1}
\]
需要重做 G15 的两个最大范数界，使损失不依赖 \(b\) 的正幂余量。以下用 \(H=\log\beta\)，\(L=\lceil\beta^2\rceil\) 仍为切盒长度。先设 \(N\ge\beta\)。

## 1　局部梯度界

保留 T3 的原盒热核估计，假设 \(e_1 r^2\log(2+r)=o(1)\)。对 \(1\le u\le r\) 及 \(f\) 在点谱 \(\lambda(\Delta_U)\le C_0/u^2\) 的子空间，证明
\[
 \|f\|_\infty+u^2\|\Delta_U f\|_\infty+u\|D_U f\|_\infty
 \le C v(u)^{-1/2}\|f\|_2 .                                  \tag{Z2}
\]
前两项用 G16 的谱投影对角。为第三项在要估的边周围按 G16 作开轴偶延拓、周期重复提升，取半径 \(3u+10\) 坐标规。记 \(M=\|f\|_\infty,\ A=\|D_U f\|_\infty\) 为全盒最大模。延拓后不增加两者。在局部规中 \(D_U=D+E\)，\(D\) 为普通差分，\(E\) 的局部系数 \(O(ue_1)\)。取帽 \(\eta\) 在目标边两端为一、半径 \(2u+4\) 外零，一、二阶差分 \(O(u^{-1}),O(u^{-2})\)。在覆盖格补零，有
\[
 \Delta(\eta f)=g+D^*j,\qquad
 \|j\|_\infty\le Cue_1 M,\quad
 \|g\|_\infty\le C\left(\|\Delta_U f\|_\infty+u^{-2}M+
                 e_1 M+(u^{-1}+ue_1)A\right).
\]
确实 \(\Delta f=\Delta_U f-D^*Ef-E^*D_U f\)。帽移过散度只多 \(Ce_1 M\)，而普通差分的交换子逐点写成
\[
 (\Delta\eta)_x f_x+
       \sum_{y\sim x}(\eta_x-\eta_y)(f_y-f_x).
\]
后一项由 \(C u^{-1}(A+ue_1 M)\) 控制，留在 \(g\) 中。

取固定充分小的 \(\delta>0\)，令 \(k=\lfloor\delta^2u^2\rfloor\)。\(u\le 2/\delta\) 直接用 \(A\le2M\)。其余在无限覆盖格用 \(K_0=I-\Delta/16\) 迭代 \(k\) 步。由 G16 的标量一、二差分核绝对和界，目标边处的普通差分至多
\[
 C\left((\delta u)^{-1}M+\delta u\|g\|_\infty+
                          \log(2+u)\|j\|_\infty\right).
\]
恢复协变差分多 \(Cue_1 M\)，取所有目标边的最大值。先选 \(\delta\) 使 \(C\delta(1+u^2 e_1)\le1/2\)，把 \(A\) 项吸收入左边。\(u e_1\log(2+u)M\le C M/u\)，故第三项成立。全程二范只在原盒取，重复提升不改变常数。

## 2　光滑截尾的逐环求和

令 \(D_U^0=I\)，\(D_U^1=D_U\)。G15 所用的二进乘子为
\(u^2 g(u^2\Delta_U)\)，\(u=r,r/2,\ldots\ge1\)，其中 \(g\) 固定光滑，支于 \([1,16]\)。最末有界尺度只需一致光滑，在谱区间外可光滑截去。证明对 \(j=0,1\)，有
\[
 \|D_U^j g(u^2\Delta_U) D_U^*\|_{\infty\to\infty}
                \le C u^{-1-j}.                              \tag{Z3}
\]
写 \(F_u(\theta)=g(8u^2(1-\cos\theta))\)，\(\theta\in[-\pi,\pi]\)，Fourier 系数为 \(a_k\)。取偶的实光滑函数 \(\rho\)，在 \([-1,1]\) 为一、\([-2,2]\) 外为零。整数 \(K=8\) 固定。以 \(\rho(k/(Du))a_k\) 截尾，\(D\ge 2K+4\)。截断部分为 \(\lambda=8(1-\cos\theta)\) 的次数至多 \(2Du\) 的多项式。余项 \(R_{u,D}\) 在 \(0\le\lambda\le16\) 满足对任意固定 \(A_0>0\)，
\[
 |R_{u,D}(\lambda)|\le C_{A_0}D^{-A_0}
                   (1+u\sqrt\lambda)^{-K}.                    \tag{Z4}
\]
为证，\(a_k\) 的 \(i\) 阶离散差分为 \((1-e^{i\theta})^iF_u(\theta)\) 的 Fourier 系数，差分方向可按此选。支长 \(O(1/u)\)，其 \(d\) 阶导数至多 \(C_{i,d}u^{d-i}\)。分部积分及零阶积分给
\[
 |\nabla^i a_k|\le C_{i,d}u^{-1-i}(1+|k|/u)^{-d}.
\]
\(1-\rho(k/(Du))\) 的 \(i\) 阶差分至多 \(C_i(Du)^{-i}\)。离散乘积公式及 \(|k|\ge Du-K\) 给余项系数的 \(i=0,K\) 阶差分绝对和至多 \(C u^{-i}D^{-A_0}\)，取 \(d>A_0+1\)。乘 \((1-e^{i\theta})^K\) 后即读出后一个估计。因 \(\sqrt\lambda=2|1-e^{i\theta}|\)，两式合并即 Z4。

对 \(D_U^jR_{u,D}(\Delta_U)D_U^*\) 的每一行按 \(u\sqrt\lambda\le1\) 和 \(u\sqrt\lambda\asymp t=2^k\ge1\) 分档。令 \(u_t=\max(1,u/t)\)。Z2 给左侧带限行二范至多 \(Cu_t^{-j}/\sqrt{v(u_t)}\)，右侧带限 \(D_U^*\) 的范数至多 \(Ct/u\)。\(v(u)/v(u_t)\le t^4\)。于是各档相加后所得行二范至多
\[
 C D^{-A_0}\frac{u^{-1-j}}{\sqrt{v(u)}}
           \sum_{t=1,2,4,\ldots} t^{3+j-K}
 \le C' D^{-A_0}\frac{u^{-1-j}}{\sqrt{v(u)}} .                  \tag{Z5}
\]
第一档按 \(t=1\) 估。真实带乘子自身的行二范以 Z2 直接估，即右端去掉 \(D^{-A_0}\)。

在图距 \(3Du+4\) 之外，多项式部分逐项为零，故该区真实乘子等于余项。从 \(D=2K+4\) 起逐次加倍作距离环，每环原标签数至多 \(CD^4v(u)\)。结合 Z5 和 Cauchy，各环行绝对和至多 \(CD^{2-A_0}u^{-1-j}\)，最内球直接用真实乘子行二范。取 \(A_0>2\) 求和即 Z3。这里不以整盒体积支付截断余项。

乘回 \(u^2\) 再求和得到 G15 的替换式
\[
 \|\mathcal L_U\|_{\infty\to\infty}\le Cr,\qquad
 \|D_U\mathcal L_U\|_{\infty\to\infty}\le C\log(2+r).
 \tag{Z6}
\]
故 T5 前三处的 \(b^3,b^6,b^3\) 依次换成 \(H,H^2,H\)。点规收缩仍用 \(r^{-1}\|h\|_\infty+\|D_U h\|_\infty\) 的原范数。其余 G15 结论未改动。

## 3　对数尺度

设 \(\varepsilon=\beta^{-1/2}\)，\(H=\log\beta\)，整数取整略去。以 \(n=\lfloor c_0\beta^{1/16}H\rfloor\) 为下界，不用实际横周作上界。取
\[
 \begin{aligned}
 r&=D=\beta^{1/4}H^{-3/2},&s&=\beta^{1/4}H^{-11/4},&
 R&=\beta^{5/32}H^{-23/16},\\
 e&=\varepsilon H^{3/5},&e_1&=\varepsilon H^{4/5},&
 d&=\varepsilon r H^{7/4},\qquad \alpha=\sqrt{B/\beta}\,H^{3/4}.
 \end{aligned}                                                       \tag{Z7}
\]
\(D\) 在本节为 HT11 的闭带宽。保留 Chart 的 \(d_0=Cer\)。取 \(B,J\) 如 T2。下列幂以 \(H\) 为底，全部为严格负数。
\[
 \begin{array}{c|c@{\qquad}c|c}
 \text{量}&\text{上端幂}&\text{量}&\text{上端幂}\\ \hline
 e_1r^2 H&-6/5& H d_0/d&-3/20\\
 H^2 r d_0&-2/5&H r d&-1/4\\
 d^2/e_1&-3/10&e/e_1&-1/5\\
 Br^2/\beta&-5&r\alpha&-7/4\\
 ve_1^2J&-17/5&vB^2H^3/\beta&-1\\
 vd^2 BJ/\beta&-13/2&vB^2d^4r^4/\beta&-9
 \end{array}
\]
例如 \(r\alpha\lesssim\beta^{-1/2}r^2 H^{5/4}\)。平坦分母中 \(\alpha\) 给的单行高斯尾 \(Ce^{-cH^{3/2}}\) 足以支付多项式个标签，正负配对费用按表中 \(vB^2H^3/\beta\) 估。G18 的有限维球半径 \(\beta^{-40}\) 仍远小于内区余量。HT5 的图数及 T11 合计每顶点付 \(CH/v\)。盒间面费用 \(\beta v/L\le C H^{-6}\)，开壁费用 \(s^2 v/(L v(s))\) 仍按负 \(\beta\) 幂趋零。

HT8–11 所需 \(e_1s^2 H,sd,Dse\) 分别以 \(H^{-37/10},H^{-5/2},H^{-73/20}\) 趋零。HT10 有 \(v(r)/v(s)\ge H^{5/4}\)，严格超过 \(H\) 的损失。带源和无源坏面尾衰减 \(C\exp(-cH^{6/5})\)，坏盒和单块求并仍可付。DA53 后 \(v(D)/v(s)\ge H^{5/4}\)。故 T13 第一式的上端改成 \(C\exp(-c H^{6/5})\)，第二式照用。这对所有固定矩阶足够。

在 Second 中令 \(Q=1+R/n,\ T=R^{-2}Q^{3/2}\)。只剩三类 \(\beta\) 幂次为零的投影费用，计入 E21 的显式对数后为
\[
 \frac{T^2}{R\varepsilon}\lesssim H^{-1/8},\qquad
 \frac{1}{s n^4\varepsilon}\lesssim H^{-5/4},\qquad
 \frac{QR}{s}\log(2+R)\lesssim H^{-1/8}.                        \tag{Z8}
\]
T14 的移格求和仍一致有界。E19、E25 的无重复小半径取 \(\lfloor n/128\rfloor\) 以下。E7、E9、E14、E19–25 其余项与 T15 同样按 \(\beta\) 的严格负幂趋零，见 `log_check.py`。因此 E3 换成 \(O_p(\varepsilon H^{-1/8})=o_{L^p}(\varepsilon)\)。Support §3–4 中只有末投影余量需趋零，故 Z1 足以给预定双表的同一结论，纵长较短的子列仍用固定段三角。

**边界及复算。** Z7 不能把 \(n\) 再直接换成 \(\beta^{1/16}\)，否则 Z8 中间一项增长为 \(H^{11/4}\)。本页不处理无对数的端点。由本目录执行 `python3 -IB log_check.py` 可复算各项有理幂。它只检查预算，Z2、Z4 和 Jensen 的解析步骤由正文给出。
