# 原点开一段空窗，再延长四根轴

ED21–35。沿 [ED1–4](BOARD.md)。这里的延拓只需普通 Wilson 正转移。最后的体积幂用 [第 84 轮 U1](../../2026-12-12/physical-axis84/UV.md) 在指定历史上的原点值。它与 [第 149 轮 DA1、57](../physical-audit149/README.md) 在允许裸区间上的估计分开使用。

## 1　有限格上同时比较两个参数

对矩形 \(\mathbf n\) 用 \(F_{\mathbf n}(s)=(\prod n_i)^{-1}\log Z_{\mathbf n}(s)\)。在单轴长度 \(h\)、其他三边固定的矩形取普通一步正转移 \(T(s)\)，其 \(h\) 次迹即 \(Z_h(s)\)，本节暂省横向下标。写
\[
 s_t=\beta(1+t),\qquad 2\le r<h\le l,\qquad
 q=h-r,\quad \alpha=q/h .
 \tag{ED21}
\]
只要所出现的相对倾斜都满足 \(s_{t'}>0\)，就有
\[
 Z_h(s_t)
 \le \operatorname{Tr}\big(T(s_{t/\alpha})^q T(\beta)^r\big)
 \le Z_l(s_{t/\alpha})^{q/l}\, Z_r(\beta).
 \tag{ED22}
\]
第一步在 \(h\) 层中取连续 \(q\) 层，将它们的相对倾斜加至 \(t/\alpha\)，留下 \(r\) 层完全不动。对窗口作所有循环平移，每根电面的平均系数是 \(s_t\)。磁面在两侧层各占一半，平均系数仍为 \(s_t\)。于是按构型 Jensen，再对原 Haar 积分。每一移位的插入积分相同，因迹的循环性。第二步按共轭指数 \(l/q,l/(l-q)\) 用 Schatten Hölder。空窗的 Schatten 范数不超过迹范数，\(T(\beta)^r\succeq0\)。无需将两个耦合处的转移对角化在共同基上。也不用在两面之间去掉 Gauss 平均。

对 \(h^4\) 次第把四根轴改为 \(l\)，每一次 \(r\) 保持不变，余轴长度均至少为 \(r\)，其空窗压强至多 \(F_r(\beta)\)。有限轮几何和给
\[
 \boxed{\quad F_l(s_t)\le F_h(s_t)
           \le c F_l(s_{t/c})+(1-c) F_r(\beta),
              \qquad c=(1-r/h)^4 .\quad}
 \tag{ED23}
\]
从此恢复立方体记号。首式是普通正转移的 Schatten 单调性。可把 \(l\) 送到无穷，使用每个固定耦合上的四轴共同下确界 \(F_\infty\)，无须假设可微。特别取 \(r=h/2\) 时，令 \(a\) 为任意共同中心，\(D_h^a(t)=F_h(s_t)-F_h(\beta)+a t\)，则
\[
 \begin{split}
 D_h^a(t)&\le \tfrac1{16} D_l^a(16t)
                +\tfrac{15}{16}\big(F_{h/2}(\beta)-F_l(\beta)\big),\\
 \Delta_l(t)&\le\Delta_h(t)+2(F_h(\beta)-F_l(\beta)),\\
 \Delta_h(t)&\le c\Delta_l(t/c)+2(1-c)(F_r(\beta)-F_l(\beta)).
 \end{split}
 \tag{ED24}
\]
末行允许一般的 \(r\)。第二行用普通单调性分别送正负倾斜，第一、三行先用 ED23，再以 \(F_h(\beta)\ge F_l(\beta)\) 估计所减的原点。

## 2　取回小盒的同裸点矩

假设 ED4 且 \(\lambda\le1/16\)。设 \(C_0\ge1\) 并有
\[
 \sup_{\lambda\le |t|\le1/16}\frac{\Delta_L(t)}{t^2}\le C_0.
 \tag{ED25}
\]
则 \(u_j\le1\) 的每个 \(h=h_j\) 在 [ED18–19](BOARD.md) 都有
\[
 R_h+Q_h(B)\le C(C_0).
 \tag{ED26}
\]
证明如下。因 \(j<J\)，ED4 在 \(j+1\) 给
\(h^4(F_{h/2}(\beta)-F_L(\beta))\le256B\)。大盒取真均值中心 \(a_L\)，\(D_L(t)\) 在小于 \(\lambda\) 的部分由凸割线控制。把 ED24 首行乘 \(h^4\)，记 \(G=(Y_h-h^4 a_L)/h^2\)，则
\[
 \log E_{h,\beta} e^{sG}
     \le C_0(16s^2+\lambda h^2|s|)+240B
     \le C_1(s^2+B),\qquad |s|\le h^2/256 .
 \tag{ED27}
\]
用了 \(\lambda h^2\le 4\sqrt B\)。特别 \(u_j\le1\) 给 \(h^2\ge4\sqrt B\)，所以可在 \(s=\pm\sqrt B/64\) 取值。由 \(e^{|x|}\le e^x+e^{-x}\) 和 \(x^{2p}\le(2p)!\,e^{|x|}\)，
\[
 \|G-EG\|_{2p}\le 2\|G\|_{2p}
 \le \frac{128}{\sqrt B}\big((2p)!\, 2e^{2C_1 B}\big)^{1/(2p)}
 \le C_2\sqrt p,\qquad p=\lceil64B\rceil .
 \tag{ED28}
\]
ED18 的 Markov 换算即给 ED26。无需比较两个均值的单独导数。顺便得到 \(|a_h-a_L|\le C_2\sqrt B/h^2\)。

## 3　同一提取可用的原点误差

令 \(k=d_N\) 为一物理单位的细格数，\(\beta=\beta(N,p,N)\) 固定在 [原历史](../../2026-12-12/physical-rg83/INPUT.md)。在 \(F_{\mathbf n}\) 内仍用裸格四体积。设
\[
 K_k=C(1+\log(2+k))^P,\qquad
 \mathcal E_h= K_k/h^4+C/(k^3 h).
 \tag{ED29}
\]
由 [第 84 轮 U1](../../2026-12-12/physical-axis84/UV.md) 的原点输入，
\[
                  0\le F_h(\beta)-F_\infty(\beta)\le\mathcal E_h .
 \tag{ED30}
\]
取物理最短边 \(s=\min(1,h/k)\)，把那里按物理四体积的上端除 \(k^4\) 即得。任一 \(h\le k\) 均可用，含随格距缩短的物理盒。这里未对 \(\beta(1+t)\) 使用该输入，也没有为小盒另选一次历史。

在 [普通 S1 限序](../physical-spectra116/RECORDS.md) 内 \(L=16u k\)，先固定物理前缀再取细格，故可令 \(u=L^{o(1)},\ k=L^{1-o(1)}\)，且 \(\beta\asymp\log k\)。只须在每个有限前缀上将格距取得足够小。于是 \(H\le k\) 时，取
\[
 B=16(1+\beta)^2+128\log(2+L)+K_k+C+1
 \tag{ED31}
\]
即够 ED4 的两条 \(B\) 界，\(K_k,C\) 可放大。这里及后文 \(B\) 只损失固定次 \(\log L\)。不掌握第 84 轮常数时，可把 ED4 的有限压强差原样作为标量输入，或以任一预定的 \(\exp(\sqrt{\log(2+L)})\) 再加前两项作 \(B\)，在充分晚的细格上一致有效，代价仍为 \(L^{o(1)}\)。

## 4　偏移裸点的无条件有限体积改进

本节不要求 ED5、ED25。除 ED30 外仅用 DA1 在任意长盒上的无源斜率上端。置
\[
 \epsilon_\beta=C(1+\log\beta)^{C'}/\beta^2,\qquad
 \psi_\beta(t)=t^2+\epsilon_\beta |t|.
 \tag{ED32}
\]
则对任意 \(h\ge 32\)、\(|t|\le1/16\) 有
\[
 \boxed{\quad
 0\le F_h(s_t)-F_\infty(s_t)\le C\left(
 \mathcal E_h+\frac{K_k^{1/4}}h\,\psi_\beta(t)^{3/4}\right).
 \quad}                                                         \tag{ED33}
\]
证明。先只取 \(2\le r\le h/8\)，于是 \(c\ge(7/8)^4>1/2\)。在 ED23 令 \(l\to\infty\)，上端减去 \(F_\infty(s_t)\)。原点差至多 \((1-c)\mathcal E_r\)。其余为
\(cF_\infty(s_{t/c})+(1-c)F_\infty(\beta)-F_\infty(s_t)\)。
先在足够大的有限 \(l\) 计算这个凸性余项。它等于 \((1-c)t\) 乘两段平均斜率之差，两段在相对参数上是 \([t,t/c]\)、\([0,t]\)，负端按有向割线读。DA1 使各段相对斜率距共同值 \(-\beta A_*(\beta)\) 至多 \(C(|t|+\epsilon_\beta)\)。送 \(l\to\infty\) 只传函数值。由 \(1-c\le4r/h\)，总费用至多
\[
 C\left[\frac{K_k}{hr^3}+\frac1{k^3 h}
                      +\frac rh\,\psi_\beta(t)\right].
 \tag{ED34}
\]
取 \(r\) 为 \((K_k/\psi_\beta(t))^{1/4}\) 截到 \([2,h/8]\) 再向下取整，\(t=0\) 取最大端。截到最大端时 \(\psi_\beta(t)\le C K_k/h^4\)。取整及最小端只改常数，得 ED33。

例如 \(h=L,\ |t|=L^{-1/2+o(1)}\) 时，
\[
 F_L(s_t)-F_\infty(s_t)=O(L^{-11/8+o(1)}),\qquad
 |\Delta_L(t)-\Delta_\infty(t)|=o(t^2)
 \quad (L^{-4/5+\eta}\le|t|\le1/16)
 \tag{ED35}
\]
对任意固定 \(0<\eta<4/5\)，末式一致成立。确实 \(K_k=L^{o(1)}\)、\(\mathcal E_L=L^{-4+o(1)}\)，除 \(t^2\) 后的新增项至多 \(C K_k^{1/4} L^{-1}|t|^{-5/4}\)。这比 [DA57](../physical-audit149/README.md) 直接在偏移点的 \(L^{-1}\beta^{-3/2+o(1)}\) 得到额外的 \(L\) 幂。它控制的是两种体积的差。热力学压强自身在这个区间的凸性余项仍可很大。
