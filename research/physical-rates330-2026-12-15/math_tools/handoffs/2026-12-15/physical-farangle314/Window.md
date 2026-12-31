# G1 与 S8 联用，原峰每个余类有许多不同的纵整数

2026-12-30。沿 [#307 S6–9](../physical-axialband307/Seams.md)、[#309 F1](../physical-velocities309/Fiber.md)、[#314 G1](Grid.md)。同一四维各向同性基本表示纯 \(SU(2)\) Wilson 历史，概率 Haar、真实偶步、全 Gauss 迹、通量、真整数重数与指定相，按实际四体积共同减法。先固定有限物理菜单、相容分母与余量，沿原提取加细扩盒，以下都在所得同一实谱上操作。先固定充分大的 \(m\)，再取任意晚的 #302 下穿峰。\(T\sim mL,\ L=\log X\)，短热时 \(x\) 在一附近，空间 \((T,1,1)\)，\(p_x(i)=e^{x\mu_i}/Z(T,x)\)，纵整数 \(k\)，两个横整数 \(\ell\)。

**结果。** S8–9 的第一组分母上端 \(AT\) 可增到某个 \(A'T,\ A'>A\)，仍保留原能量带宽及指数精度。在 [#307 S28](../physical-axialband307/Windows.md) 的每只半宽 \(H\) 深负带中，对任意 \(Q\le cT\) 和每个余类 \(r\)，有 \(\ge c TH/Q\) 个不同的 \(k\equiv r\pmod Q\) 各自带两个精确横零，且
\[
 cTH\le |k|\le C(TH+T^{3/2}\sqrt{\log T}).
\]
每个这样的 \(k\) 另有带内宽 \(e^{-\lambda H}\) 的小窗，同时给原权至少 \(e^{-C_mR}\) 与整数计重至少 \(X^{1+B_n}e^{c_mR}\)。当 \(H\ge C\sqrt{T\log T}\)，在一整段 \([aTH,2aTH]\) 和反号段内，任一所列余类中可取到至少 \(1-\epsilon\) 比例的全部整数。\(a,c,\lambda>0\) 可依赖 \(\epsilon,m\)。证明见 §3。另有临界偏置和信息界，见 §4–5。

## 1　有理角之间的小区间

记 \(e(v)=e^{2\pi i v},\ s=T\theta,\ d=1/A,\ 1\le A\le2,\ N=\lfloor AT\rfloor\)。在周长 \(T\) 的圆上取所有非平凡最简点 \(Ta/p,\ 2\le p\le N\)。以下几何沿 [F4](../physical-velocities309/Fiber.md)，给出改变半径后的具体用法。

取固定小 \(h>0\)，令 \(J=\lceil C_0/h\rceil\)，其中 \(C_0\) 充分大。若
\[
 |s-Tj/q|_{\rm circ}\ \ge\ (d-h)/q
 \quad\text{对所有最简 }j/q,\ 1\le q\le J,
 \tag{R1}
\]
则在距 \(s\) 至多 \(4h\) 内有长 \(h\) 的区间，至少含 \(c_0 hT\) 个上述节点，任意两点间距至少 \(1/(4T)\)。\(c_0\) 不依赖 \(h\)。

确实先加入 \(0/1\)。相邻 Farey 分数分母 \(q,q'\) 有 \(q+q'>N\)，间距 \(T/(qq')\)。这些关系也可逐级插入中项证明。暂删 \(q\le J\) 的每个小分母点及两侧相邻空隙，单侧至多 \(T/[q(N-q)]\le d/q+O(1/T)\)，不同删区相距趋于无穷。由 R1，落在删区内的 \(s\) 可移至最近端点，距离至多 \(h+O(1/T)\)。故在规定距离内可放入避开删区内部的长 \(h\) 区间。若只要求 \(s\) 在全部删区外，直接放入即可。

考虑与此段相交的其余空隙，按较小分母属于 \([B,2B)\) 分组，\(B=2^iJ\)。各空隙长至多 \(2/B\)，较小分母端点间距至少 \(T/(4B^2)\)，每点至多贡献两次。该组总长至多 \(C(1/B+hB/T+1/T)\)。累加至 \(B\le bT\)，先取 \(C_0\) 大，再取 \(b\) 小，足够大 \(T\) 时总长不足 \(h/2\)。剩余每条长至多 \(2/(bT)\)，故节点数足够。端点分母上端给间距下端。

## 2　全实角上的有限个例外区及增大分母

取任意非负权 \(\nu\)，质量至多 \(T^D\)，其中 \(D\) 固定。令
\[
 \Phi(s)=\sum_{k\in\mathbb Z}\nu(k)e(ks/T).
\]
只需对某固定 \(\sigma>0\) 有全部上述节点上的 \(|\Phi|\le e^{-\sigma T}\)，并且对任意固定小 \(\eta>0\) 有
\[
 \nu(|k|\ge\eta T^2)\le e^{-\sigma_\eta T},\qquad \sigma_\eta>0. \tag{R2}
\]
同一论证允许复权，此时 R2 及总质量改用全变差。由 G1，任意模至多 \(T^D\) 的原热权乘子自动满足 R2。

**所有满足 R1 的实点上同时有**
\[
                           |\Phi(s)|\le e^{-\sigma' T}.           \tag{R3}
\]
截去 \(|k|\ge\eta T^2\)。在 §1 的区间内取 \(n=\lfloor c_0 hT\rfloor\) 个节点作实变量 Lagrange 插值。在 \(s\) 处权重绝对值和至多
\[
 \frac{(32 hT)^{n-1}}{(n-1)!}\le C_1^n .
\]
这是按排序后两侧分别有 \((i-1)!(n-i)!\) 的分母得到的。截断和的实部、虚部分别用 \(n\) 次导数，余项总共至多
\[
                  2T^D(8\pi e\eta hT/n)^n .
\]
先选 \(\eta\) 使括号小于 \(1/4\)，再取 \(h<d/8\) 足够小使 \(c_0 h\log C_1<\min(\sigma,\sigma_\eta)/4\)。节点上的截尾误差同乘 \(C_1^n\)，最后在 \(s\) 补回尾，得 R3。\(J\) 虽大但从此固定。

取 \(A'=1/(d-h)>A\)。最简 \(a/p\) 若 \(N<p\le A'T\)，则与任一小分母 \(j/q\) 相距至少 \(1/(pq)\)。移到 \(s\) 坐标即满足 R1。所以 S8 第一组可保留 \(|u|\le r_0\) 而增大分母。对 S9 先用任意 \(|b_\ell|\le1\) 乘横标记，再作 R3，最后对 \(b_\ell\) 取上确界。R2 始终用原概率。没有让新的分母成为无损反复迭代的起点。

对 [F12](../physical-velocities309/Fiber.md) 的报告 \(W=(\ell,\mu+V_0/r_0)\)，取 S8 的筛选律并允许再限任意横整数事件，归一量至少 \(T^{-D}\)。令 \(\nu_W\) 为报告后的整数条件律。由 F1 求和与 R2 的平均版，除去报告概率 \(e^{-cT}\)，可同时使旧节点上的条件模和及条件大整数尾满足各自指数界，指数率减半即可。故对每份余下报告，R3 和扩大的全部节点同时成立。有限反演给
\[
 E\sup_{Q\le A'T}\max_{r\bmod Q}|Q\nu_W(k\equiv r\bmod Q)-1|
               \le e^{-c'T}.                                      \tag{R4}
\]
坏集上用 \(Q=O(T)\)。这里增大的是一份给定的 \(A\)，依赖该份输入的指数率。

## 3　把有限个例外区反演到每个整数

先取一般的概率 \(\nu\)，满足 §2，另有
\[
             \nu(|k|\ge U)\le 1/(4M),\quad
 U=C_U T^{3/2}\sqrt{\log T},\qquad M=\operatorname{lcm}(1,\dots,J).
 \tag{R5}
\]
G1 与多项式归一损失给 R5，只需增大固定 \(C_U\)。由旧节点反演，每个 \(t\bmod M\) 的质量至少 \(1/(2M)\)，所以在 \(|k|\le U\) 中有 \(k_t\equiv t\bmod M\) 使 \(\nu(k_t)\ge T^{-3}\)。虽然 \(M\) 可以很大，只在固定后要求 \(T\) 充分大。

在 R1 未覆盖的弧上作 Fourier 反演。对 \(\mathcal A=\{j/q\bmod1:(j,q)=1,\ 1\le q\le J\}\)，取各弧半长 \(d_q=(d-h)/q\)。它们在 \(s\) 坐标中最终不交。对实变量 \(v\) 令
\[
 f_t(v)=\Re\sum_{j/q\in\mathcal A} e(-tj/q)
       \int_{-d_q}^{d_q}\Phi(Tj/q+u)e(-v u)\,du .
\]
于是
\[
 |f_t^{(n)}(v)|\le C_J(2\pi d)^n,\qquad
 |f_t(k/T)-T\nu(k)|\le T e^{-\sigma'T}
                    \quad(k\equiv t\bmod M).                        \tag{R6}
\]
关键是截去的**整段**角积分都指数小。\(f_t\) 不需要逐点非负。

给定 \(0<\epsilon<1/2\) 和充分小的 \(\lambda>0\)。存在固定 \(a,c>0\)，使
\[
 C\log T\le H\le T,\qquad Q\le cT                                      \tag{R7}
\]
时，任给 \(t\bmod M\)、\(r\bmod Q\) 且两者相容。在任意长 \(a TH\)、距锚点 \(k_t\) 最远不超过 \(4aTH\) 的实区间内，满足两项同余的整数中至少 \(1-\epsilon\) 比例有
\[
                              \nu(k)\ge e^{-\lambda H}.             \tag{R8}
\]

证明如下。设这两项同余的公差为 \(D_0=\operatorname{lcm}(M,Q)\le McT\)。若坏点超过 \(\epsilon\) 比例，它们至少有 \(\epsilon aTH/(2D_0)\) 个。取 \(n=\lfloor bH\rfloor\)，按坏点排序每隔 \(\lfloor \#\mathrm{bad}/n\rfloor\) 个取一枚，选出 \(n\) 个。选择 \(c\) 足够小使坏点数至少 \(2n\)。在 \(v=k/T\) 坐标，间距至少 \(\epsilon a H/(4n)\)，距锚点至多 \(4aH\)。在锚点对 \(f_t\) 作实插值，权绝对值和至多 \((C_2/\epsilon)^n\)，和 §2 同一阶乘计算。由 R6，
\[
 |f_t(k_t/T)|\le (C_2/\epsilon)^n T(e^{-\lambda H}+e^{-\sigma'T})
                         + C_J(8\pi e d\,a H/n)^n .
\]
先取 \(0<\lambda<\sigma'\)，再使 \(b\log(C_2/\epsilon)<\lambda/4\)，最后选 \(a\) 使末项括号小于 \(1/4\)，并按上述要求选 \(c\)。取 R7 中 \(C\) 充分大，两项之和小于 \(T^{-2}/2\)，与锚点的 R6 矛盾。

任给 \(r\bmod Q\)，可选 \(t=r\bmod M\) 并从 \(k_t\) 沿绝对值增大的方向走 \(aTH\) 至 \(2aTH\)。由 R8 得到至少 \(c_1TH/Q\) 个 \(r\bmod Q\) 的不同整数，各自满足 R8 和
\[
                 aTH\le |k|\le U+2aTH.                            \tag{R9}
\]
若 \(H\ge C'\sqrt{T\log T}\)，则 \(U\le aTH\)，区间 \([aTH,2aTH]\) 与反号区间各自对每个 \(t\) 都适用。按相容的 \(t\) 汇总，任一余类在两个区间内分别只有至多 \(\epsilon\) 比例的例外。若还需一个任意小固定速度上端 \(\eta T^2\)，可预先取 \(2a<\eta/2\)。

### 回到原峰与 S28

沿 [S28–30](../physical-axialband307/Windows.md) 的 \(x=1-s_1/T,\ s_1\in[R,2R]\)，令 \(Y=-\mu,\ B=B_nL\)。对
\[
 C_m\sqrt{T\log T}\le R\le c_mT,\qquad C_m\log T\le H\le c_m'R
\]
在 \([B+\gamma_mR/2,D_mT]\) 中有一只长至多一、中心为 \(y_0\) 的窗，\(p_x\) 下该窗与 \(\ell=0\) 相交的质量至少 \(T^{-3}\)。这是 S28 用 R5 及删带外两端后的同一分箱，改为宽一。选 S8 核心覆盖这段及固定外扩。将 \(y_0\pm H\) 留作外窗，缩小 \(c_m'\) 保证都在 \(Y\ge B+\gamma_mR/4\)。S29–30 用到的内窗质量及外窗相交时的直径上端不变，故仍能选至少
\[
                    c_mR/(H+\sqrt{T\log T})
\]
只不交外窗。每只窗按各自的 \(x\) 处理。

取 \(N_0=\lfloor r_0H/8\rfloor\)，以
\[
 \mathbf1_{\ell=0} F_T(\mu/T)
   \operatorname{sinc}^{\,2N_0}\!\big(r_0(Y-y_0)/(2N_0)\big)\,dp_x
 \tag{R10}
\]
归一后读 \(\nu\)，其中 \(\operatorname{sinc}u=\sin u/u\)。最后一因子是支撑于 \([-r_0,r_0]\) 的概率测度的特征函数，内窗上至少 \(1/2\)，外窗以外至多 \(e^{-c_3 H}\)。归一量至少 \(T^{-3}/4\)。因此 S9 给 §2 节点，G1 给 R2、R5。先定 \(\lambda<c_3/2\) 并满足 R8 证明中的要求。撤去筛选，R8 的每个 \(k\) 都有
\[
 p_x\{k,\ell=0, |Y-y_0|\le H\}\ge T^{-3}e^{-\lambda H}/8 .
\]
按至多 \(C H e^{\lambda H}\) 只宽 \(e^{-\lambda H}\) 的闭窗覆盖，边缘短窗可在外窗内补齐。每个 \(k\) 至少有一只窗 \(I_k\) 使 \(\mathcal C_k=\{k,\ell=0,Y\in I_k\}\) 有 \(p_x(\mathcal C_k)\ge e^{-3\lambda H}\)，取 \(H\ge C_m\log T\) 的常数充分大。由 S28 的
\(\log Z(T,x)\ge L+s_1B/T+\gamma_m s_1^2/T-O_m(1)\)，
\[
 \log \#\mathcal C_k\ge(1+B_n)L+
          x\gamma_m R/4-3\lambda H-O_m(1).
\]
再缩小 \(c_m'\) 保住 \(c_m R\)。用 \(Z(T,1)\asymp_m X,\ Y\le C_mT,\ s_1\le2R\) 撤回得到
\[
 \boxed{\quad p_1(\mathcal C_k)\ge e^{-C_mR},\qquad
         \#\mathcal C_k\ge X^{1+B_n}e^{c_mR}. \quad}               \tag{R11}
\]
外窗按 \(R,H\) 共用，每个 \(I_k\) 可以不同。也可一开始对每个合格 \(k\) 固定一只内小窗，之后无需随余类改动。没有主张任意宽一窗都达到该下端。

## 4　#309 临界偏置的分支

对 §2 的任一概率，包含 R4 的每份好报告及 R10 的归一律，令 \(P=2\pi k/T,\ P_T=\min(|P|,T)\)。有某个 \(a_0<\pi d/2\) 及 \(\rho,c>0\)，使
\[
 \log E_\nu\left[\cosh(a_0 P_T/\log T)\mid k\equiv r\bmod Q\right]
            \ge cT^\rho/\log T,\qquad Q\le cT.                   \tag{R12}
\]
对好报告时 \(\nu\) 取 \(\nu_W\)。因此 [F2、F13](../physical-velocities309/Fiber.md) 在这些实际律上的有界偏置前件不能成立。此处比较的是原先付过的 \(A\)。

取 \(s\in[s_0,d],\ s_0=d-h/2\)。所有 \(s+Tj/Q\) 同时满足 R1。若 \(j/Q\) 等于小分母中心，其到该中心距离为 \(s\)，到其余中心距离趋于无穷。否则到任何小分母中心的距离至少 \(T/(QJ)-d\)，取 \(c\) 足够小即可。由 R3 及余类反演，条件特征函数模在该段至多 \(e^{-c_4T}\)。取
\[
 a_0=\pi(d-h/4)/2,\quad\gamma=a_0/\log T,\quad
 \rho=1-\pi s_0/(2a_0)>0 .
\]
在条件律上用 [V4](../physical-velocities309/Strip.md) 的圆盘法。具体地，若 \(M=E\cosh(\gamma P_T)\) 的对数低于 \(\gamma T/4\)，删去 \(|P|\ge T\) 只损 \(2e^{-3\gamma T/4}\)。余下余弦和在高 \(\gamma\) 的条带内模至多 \(M\)。在 \([s_0,s_0+\gamma/4]\) 等距取 \(n=\lfloor c_5\gamma T\rfloor\) 点。映到圆盘后两个节点的伪双曲距离至少 \(c|i-j|/n\)，故有限 Blaschke 插值的上端至多 \(C^n e^{-c_6\gamma T}\)。取 \(c_5\) 足够小，减去插值再除去零因子，用最大模传回零点，得到
\[
 1-O(e^{-c_7\gamma T})\le
 (M+O(e^{-c_7\gamma T}))
           \exp[-c_8\gamma T e^{-\pi s_0/(2\gamma)}].
\]
这给 R12。若 \(\log M\ge\gamma T/4\) 直接成立。

令 \(\nu\) 为 R10 或 [SA13](../physical-velocities309/Signal.md) 工作律。G1 给 \(\nu(|P|\ge v\mid k\equiv r\bmod Q)\le C T^5 e^{-c v^2/T}\) 于 \(0\le v\le T\)。用尾积分，取 \(V=C_6\gamma T<T\)，先令 \(C_6\) 足够大使 \(\gamma v\le c v^2/(2T)\) 于 \(V\le v\le T\)，得
\[
 E[e^{\gamma P_T};\,|P|\ge V\mid k\equiv r\bmod Q]\le e^{-c_9\gamma^2 T}.
\]
于是 \(\log M\le C\gamma^2 T\)。在 R10 上若还取 \(H\ge C_{10}T/\log^2 T\)，则限制在 \(|Y-y_0|\le H\) 外且 \(|P|<V\) 的偏置代价至多 \(C T^5 e^{\gamma V-c_3 H}=o(1)\)。余下正和撤筛并乘回归一量与余类质量只损多项式。任取 \(0<\beta<\rho\)，按 \(O(T^3 e^{T^\beta})\) 个单整数、宽 \(e^{-T^\beta}\) 能窗分箱，某格 \(\mathcal C=\{k=k_*,\ell=0,\mu\in I\}\) 满足
\[
 \begin{split}
 k_*&\equiv r\bmod Q,\quad cT^{1+\beta}\log T\le |k_*|\le C T^2/\log T,\\
 \log p_x(\mathcal C)+a_0 |P(k_*)|/\log T&\ge T^\beta,\qquad
             p_x(\mathcal C)\ge e^{-C T/\log^2T}.
 \end{split}\tag{R13}
\]
SA13 在原峰 \(x=1\) 的固定负带用同一步，不需扣除 R10 的窗外代价。R10 可取 \(R=K_mT/\log^2 T\)，先定所需 \(H=C_{10}T/\log^2 T\)，再把 \(K_m\) 固定得足够大。代回 R11 的计重式得
\[
 \#\mathcal C\ge X^{1+B_n}e^{c_m T/\log^2T},\qquad
 p_1(\mathcal C)\ge e^{-C_m T/\log^2T}.
\]
R13 中的正偏置下端仍属 \(p_x\)。R8 与 R13 不保证取同一个格。

## 5　信息上端与原峰平台

用 [C5](Cut.md) 的完整粗二阶矩和 G1，对 \(0<p<2\)，
\[
 E|k|^p\le C_pT^{3p/2}+CT^{3p}e^{-c(1-p/2)T}\le C'_pT^{3p/2}.
\]
前项只积分到 \(T^2\)，后项用 Hölder。与 [SA6](../physical-velocities309/Tails.md) 合用，在该页所需 \(A_n(x)\ge a_*>0,\ y=z=1\) 下，令 \(\mathsf P=(k,\ell)\)。对任意 \(1/3<\alpha<1\) 有
\[
 \sum_v p_x(\mathsf P=v)^\alpha\le C_{\alpha,m}T^{(5/2)(1-\alpha)}.
 \tag{R14}
\]
确实选 \(p<2\) 接近二和整数 \(r\) 足够大，使
\((1/p+1/r)(1-\alpha)<\alpha\)。令
\(D_*=\max(1,(|k|/T^{3/2})^p,(|\ell|_\infty/\sqrt T)^{2r})\)。
在 \(2^j\le D_*<2^{j+1}\) 的质量至多 \(C 2^{-j}\)，三元组数至多 \(C T^{5/2}2^{(1/p+1/r)j}\)。对每层用凹性再求和。将原谱另分成 \(N\) 只互不交能箱 \(J\) 时再付 \(N^{1-\alpha}\)，由 Markov 得
\[
 p_x\{-\log p_x(\mathsf P,J)>(5/2)\log T+\log N+u,\ \text{落箱}\}
 \le C_{\epsilon,m} e^{-(2/3-\epsilon)u},\qquad 0<\epsilon<2/3.
\]
没有由此得到 \(\alpha=1/3\) 的端点。

在原峰令 \(q=p_1(\mathsf P\ne0)\le1/2\)，这里用 [#313 Bulk B1](../physical-plateau313/Bulk.md)，仅用 E1 与 \(Z(T,1)=2h_n+O_m(T)\) 也够。把 R14 限在非零部分并除 \(q^\alpha\)，再用条件 Shannon 熵不超过该阶 Rényi 熵，得
\[
 H_{p_1}(\mathsf P)\le h_2(q)+q\left(\tfrac52\log T+C_{\alpha,m}
                      +\tfrac{\alpha}{1-\alpha}\log(1/q)\right)
                  \le \tfrac54\log T+C_m .                       \tag{R15}
\]
若 \(q=0\) 直接成立。反向用 S6 证明中固定负带未限横整数时的质量下端，\(m_0=E_{p_1}F_T\ge c_m\)。在此筛选概率上 R4 给 \(H(k\mid W)\ge\log(A'T)-o(1)\)，因为任一模数余类的最大条件概率至多 \((1+e^{-cT})/Q\) 于好报告上。把原律写成筛选律与余下概率的混合，熵凹性给
\[
 H_{p_1}(\mathsf P)\ge H_{p_1}(k)\ge c_m\log T-O(1).
\]
沿 [#313 R1–2](../physical-plateau313/Right.md) 的额外右侧下降分支，可让筛选核心包含整段深带，故下端可改为 \(\tfrac12\log(A'T)-o(1)\)。R15 的上端不需要此分支。上述推导只约束同史条件下的原峰，未验证普通 S1、共同正隙或单尺度 32。

### 报告能传递多少信息

R4 另给一条不假设偏置有界的互信息上端。令 \(\nu\) 是该处的筛选工作律，归一质量 \(m_0\ge T^{-D}\)，\(W\) 为 F12 报告。以 \(K=C T^{3/2}\sqrt{1+\log(1/m_0)}\) 截断，\(C\) 充分大。由 G1，从 \(K\) 至 \(T^2\) 的尾积分除以 \(m_0\) 后至多 \(C'T^{3/2}\)，更远的部分由 C5 与 G1 付 \(C T^3 e^{-cT/2}/m_0\)，故 \(E_\nu|k|\le C''K\)。同整数概率 \(e^{-|j|/K}/\sum_ne^{-|n|/K}\) 比较，得到 \(H_\nu(k)\le\log K+O(1)\)。再减去 R4 的条件熵下端，
\[
 I_\nu(k;W)\le\tfrac12\log T+
     \tfrac12\log\!\big(1+\log(1/m_0)\big)+O_m(1).             \tag{R16}
\]
因此双横零的 SA13 最多多出 \(\tfrac12\log\log T\)，不限制横标记且 \(m_0\ge c_m\) 时该项有界。

若另有 #313 R1，选 S8 核心覆盖 #313 R2 深带，筛选质量为 \(1/2+O(e^{-cT})\)。平台与深带之外剩余原权指数小，故对整个原峰律，
\[
 p_1(k\equiv r\bmod Q)=
 \tfrac12\mathbf1_{r=0}+\tfrac1{2Q}+O(e^{-c'T})
                   \qquad(1\le Q\le A'T).
\]
特别 \(p_1(k=0)\le 1/2+1/(2\lfloor A'T\rfloor)+O(e^{-c'T})\)。沿用 R15 的分拆，只读纵整数时用给定非零事件后的绝对一阶矩 \(CT^{3/2}/q\) 与双边几何分布比较，得到 \(H_{p_1}(k)\le(3/4)\log T+O_m(1)\)。给报告后再给筛选是否通过的标志只会降低条件熵，故 \(H_{p_1}(k\mid W)\ge(1/2)\log(A'T)-o(1)\)，于是
\[
                  I_{p_1}(k;W)\le\tfrac14\log T+O_m(1).
\]
这些上端没有推出互信息趋零。

**有限复算。** 在本目录运行 \(\mathtt{python3\ -IB\ gridaudit.py}\)。脚本另核 79,900 组新增分数到旧小分母的间距下端、450 组有限弧重构和 360 组等差数列抽点。三角形弧只检验 R6 反演的相位，不承担 S8 与 G1 的原场前件。
