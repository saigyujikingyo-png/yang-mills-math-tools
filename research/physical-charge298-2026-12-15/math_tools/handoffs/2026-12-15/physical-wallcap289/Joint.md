# 同时测试所有分离盒，删失可取固定正幂

接 [IA1–13](Arcs.md)、[IS1–17](Score.md)、[IW1–10](Slot.md)、[IM1–5](Series.md)。保持 [原史和两窗](Notes.md)。本页的求和只限同一配对，先给未动墙键和表值，再选整个盒族。任何依赖实际接缝的掩膜都先用未掩膜表支配。

## 结论

在 IM1 的相同控制、四倍放大盒同层不交、异层预置全局循环格距至少 \(40R+100\) 和相同槽宽下，IM2 的 \(\exp(-c_pL^{2/3})\) 可换为 \(k^{-\eta}\)，\(\eta>0\) 固定。盒数可增长。另一个同样有固定正幂的充分条件为
\[
 n_j\le C_0(L\ell/\rho)^{1/4},\qquad
 t_j=(\ell E_j)^{1/3},\qquad \sum_j t_j\le c_1.                 \tag{AJ1}
\]
因此 \(M\ge1\) 只盒，\(E\le c/(M^2\ell)\) 足够。由 Hölder，\(\sum(\ell E_j)^{1/3}\le(M^2\ell E)^{1/3}\)。当 \(\beta\asymp L\) 时半边能取到 WI1 的 \(O((L\ell)^{1/4})\)，\(\rho\to0\) 时 AJ1 另放宽 \(\rho^{-1/4}\) 倍。两种条件均可与 [IP1–9](Product.md) 允许的固定小费用背景合用。常数可依 \(C_0,p\)、形状、余量和裸上档，独立于盒数和表。

## 1　逐盒预算

只计 \(t_j>0\) 的盒。先证以下共同条件足够。存在 \(\gamma_j>0\) 及 \(D_j\le R\) 为二幂，满足
\[
 \rho E_j+\gamma_j^2+\mu_j\le C t_j^3,\quad n_j^2D_j^2\le C L,\quad
 D_j/n_j\le \sqrt{t_j},\quad \rho m_j/D_j^2\le C t_j^2.        \tag{AJ2}
\]
允许某些盒不取 \(D_j\)，直接查 \(\rho m_j\le C_* t_j^2\) 并只改首墙。\(D_j<2^{16}\) 也归此类，\(C_*\) 固定可大。\(\mu_j\) 为 IA1 的加权角尾。全部支撑限于各核心。

IM1 直接取其 \(t_j,\gamma_j=\Theta_j,D_j\) 即得 AJ2，见 IM4。对于 AJ1，省略下标，在四倍盒用 \(\theta\) 沿行到空环的望远镜得 \(m\le Cn^2E\)。镜像后用 RB9 的标量证明，截在 \(N=\lceil e^{3\ell}\rceil\)，低频上端 \(C(\sqrt m/n+\sqrt{\ell E})\)，高频平方和 \(\le C n^2 E e^{-6\ell}\)。取 \(\gamma=C'\sqrt{\ell E}\) 大于两倍低频上端，则
\[
 \mu\le C\rho n^2 E e^{-6\ell}\le C\sqrt{\beta\ell} E e^{-6\ell}\le C t^3 .
\]
只用了确定的角差和空环，没有下端概率。取最大二幂 \(D\le\min(R,\sqrt L/n,n\sqrt t)\)。前两项分别趋于无穷，第二项至少 \(C_0^{-1}(\beta/\ell)^{1/4}\)。若最小值小于 \(2^{16}\)，就有 \(n^2t<2^{32}\)，故 \(\rho m\le C_*t^2\)。否则
\[
 \rho m/D^2\le C E(\ell n^2/L+\rho n^4/L+\rho/t)
              \le C (t^3+t^2) .
\]
这里 \(n^2/L\le C_0^2\sqrt{\ell/\beta}\)，\(\rho n^4/L\le C_0^4\ell\)。缩小 \(c_1\) 保证所有 \(\gamma_j\) 足够小。AJ2 成立。

## 2　逐盒误差

下标 \(j\) 只计 \(D_j\ge2^{16}\) 的盒。按 IM5 定义 \(W_j,J_j\)，将其 \(b_j\) 改为
\[
 b_j=\rho E_j+\gamma_j^2+\mu_j+\gamma_j\sqrt{W_j}.
\]
在两端同时通过 IA3 时，IM5 三行仍成立。

为核对允许角尾的细节，IA5 的实际 \(G_r,B_u\) 未动，IA9 的竞争者误差新增 \(C\mu_j\int_{u_1}^{\infty}du/(ur^2)\le C'\mu_j\)。IA11 用 \(\gamma_j\sqrt{W_j}\) 保留 Cauchy 的实际因子，首档 \(\le C(\rho E_j+\gamma_j^2\mathcal S_j)\)。IA10、IA12、IS3 的测试角均已投影，只读 \(A\) 及其运输。IS12 的 \(w\) 由 \(|B-G_r|+h\) 控制，其加权质量多付 \(C\mu_j\)。在 IS13 取 \(P=\chi\operatorname{Im}B\) 时同样有 \(\rho\int_*r^{-2}\|P-A_r\|^2\le C_p+C\mu_j\)，与 IA11 配对只需 \(C_p\sqrt{b_j}\)。外环仍有 \(G_r=1\)，切向换位误差保留 \((D_j/n_j)\sqrt{W_j}\)。IA11 的上确界支付 \(s>D_j/8\) 至 \(4D_j\) 的固定数目外档，内档以 \(C J_j\) 支付。吸收 \(C_p\gamma_j\sqrt{W_j}\) 后，
\[
 \begin{split}
 W_j&\le C_p(J_j+t_j^3),\\
 |\rho(S_{1,j}'-S_{0,j}')-2J_j|&\le C_p\left(t_j+t_j^{3/4}W_j^{1/4}
                                               +t_j^{1/2}W_j^{1/2}\right),\\
 \sup_{|z|\le1}|\rho S_{\tau,j}''(z)|&\le C_p(W_j+t_j^2).
 \end{split}                                                       \tag{AJ3}
\]
其中 \(S_{\tau,j}\) 为只使用该盒速度时的作用，导数在零点取值，末行由 \(2\gamma_j\sqrt{W_j}\le\gamma_j^2+W_j\) 得。每一几何候选的 \(\mathcal S_j\le C_p\) 先统一付过，未求和 \(\sum_j \mathcal S_j\)。

## 3　同一原场同时换元

令 \(T=\sum_j t_j\le c_1\)，本节的 \(T\) 是预算总和，与形状参数分别记读。大盒合计 \(W=\sum W_j, J=\sum J_j\)。对每个真实端点，用大盒各自的 IS1–2 速度同时换元，小盒在测试中不动。活跃键限于切向半径 \(3n_j\) 内，所遇面只外伸一步。IS2 内场路径保持切向坐标，给定的过去墙不动。不同层由全局格距隔开。未动的控制可共同读取。故一张面至多遇到一盒的活动键，导数严格相加，内场导数矩阵在固定未动键后分块，首墙速度为给定常数。IA3 的外扩检查区即便相交也不影响这些事实。

将 AJ3 逐式合计，第二行对两项分别用 Hölder 和 Cauchy，得
\[
 \begin{split}
 W&\le C_p(J+T^3),\\
 |\rho(S_1'-S_0')-2J|&\le C_p(T+T^{3/4}W^{1/4}+T^{1/2}W^{1/2}),\\
 \sup_{|z|\le1}|\rho S_\tau''(z)|&\le C_p(W+T^2),\\
 \log|\det dF_z|&\ge -C |z|\sum_j\gamma_j n_j^2D_j^2
                      \ge-C'|z|L T^{3/2}.
 \end{split}                                                       \tag{AJ4}
\]
最后一行是逐块 IS16，不用 \(\max\gamma_j\) 去乘全部盒的总维数。

先取固定 \(\xi>0\)，再令 \(c_1\) 足够小。若 \(J\ge\xi\)，则 \(W\le C_p' J\)，AJ4 第二行的误差至多 \(J\)，故至少一端有 \(|\rho S_\tau'|\ge J/2\)，且该端 \(\sup|\rho S_\tau''|\le C_p''J\)。取相反号固定小步长 \(z\)，Taylor 使密度增长至少 \(e^{|z|LJ/4}\)，体积损失至多 \(e^{|z|LJ/8}\)。在给定控制及原表值后，盒族、\(J\) 和所用过去墙都固定。这给每一端的原圆坏事件概率 \(\le 2e^{-c\xi L}\)。由 IA2 及事先按任意高幂取的 IA3 得
\[
                   \nu\{J\ge\xi\}\le C k^{-\eta}.              \tag{AJ5}
\]
全程没有对组合数并界。成功分解若有多种，只取事先排序中的首种。

## 4　开槽与背景

在 \(J<\xi\) 上，各大盒按 IW4 使用 \(D'_j=D_j/256\)。小盒直接只动首墙。取所有单个允许几何的共同开槽面价事件，普通圆失效 \(O_p(k^{-p})\)。由 IW5–7 的逐项估计，合计
\[
 L^{-1}\sup| (\log b(M_z U))'' |\le C_p(\xi+T^2),\qquad
 L^{-1}\log J_z(U)\ge-C T^{3/2} .
\]
这里 \(J_z(U)\) 为 Jacobian。每只大盒用到的 \(\sum_{s\le4D'_j}\bar K_s\le C J_j\) 取实际 \(J_j\)，其余每盒的 \(\mu_j+\gamma_j^2+\rho E_j+\rho m_j/D_j^2\le C t_j^2\)。小盒付 \(C_* t_j^2\)。先选 \(\xi\) 再选 \(c_1\)，使 IW8 所需损失 \(\le L/2\)。用 IW9–10、SKT35、SKT4–5 得 WI3 的全部误差。

IP1 的局部因子取上述盒族时，IP3 使用 AJ5 之前的单端概率 \(O(k^{-\eta_0})\)，故可先固定所有盒族常数，再选固定 \(C\varepsilon<\eta_0/4\)。IP2 的面差平方总和按每一盒限制后都不超过原上端，足以把原中点的单盒好事件推到 \(U_1\)。这一步只增加统一的单盒常数，仍在带 \(\gamma_j^2\) 的估计内。将 \(|z|\le1\) 放到 \(|z|\le2\) 只改固定常数。IP4–9 对合成的同一个 \(H_z\) 原样成立。此处不需要令背景费用随格衰减。
