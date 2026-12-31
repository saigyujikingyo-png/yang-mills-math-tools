# 将实高频的偏差归约到小分母附近的移位节点

2026-12-31。沿 [#319 Nodes R2](../physical-coldgap319/Nodes.md) 的同史、子列与记号。设 \(Y/T=\tau\) 在正紧段，\(x=1+v/T\)，实数 \(v\) 有界，取 \(T\Delta\to D<\infty\) 的子列。写
\[
 E_Y=e^{v\tau a_*}E(\tau),\qquad
 G_\theta(Y)=\sum_{k\in\mathbb Z}g_Y(k)e^{2\pi i k\theta}.
\]
平台只在零频整行扣一次。按 [#320 Subarc §6](../physical-subarc320/Subarc.md) 和 [Full F1](../physical-subarc320/Full.md)，实系数满足
\[
 \sum_k|g_Y(k)|\le C,\qquad
 \sum_{|k|\ge K}|g_Y(k)|\le C e^{-c\min(K^2/Y^3,Y)}\quad(K>0).
                                                               \tag{G1}
\]
固定 \(0<\epsilon\le1/4\)，令 \(d=1+\epsilon/2,\ Q=\lfloor Y/d\rfloor\)。R2 给
\[
 \sup_{(p,q)=1,\ 2\le q\le Q}|G_{p/q}(Y)-E_Y|=o(1).             \tag{G2}
\]
若所求实高频门槛更大，先缩小 \(\epsilon\)，用缩小后的参数取 (G2)。

**结论。** 若沿一列实角有
\[
 Y\,\mathrm{dist}(\theta,\mathbb Z)\ge1+\epsilon,\qquad
                    |G_\theta(Y)-E_Y|\ge\delta>0,                \tag{G3}
\]
则经整数平移和反射，晚层可取
\[
 \begin{gathered}
 \alpha=p/q\in(0,1/2],\quad (p,q)=1,\qquad 2\le q=o(\sqrt Y),\\
 qY\max\{|\theta-\alpha|,|\eta-\alpha|\}< d\le 9/8,\\
 \eta+x/Y=l/j,\quad(l,j)=1,\quad 10Y<j\le20Y,\qquad
 |\eta-\theta|\le\frac{3q}{10Y^2}=o(Y^{-3/2}),\\
 |G_\eta(Y)-E_Y|\ge\delta-o(1),\qquad
 Y\,\mathrm{dist}(\eta,\mathbb Z)\ge1+\epsilon/2 .
 \end{gathered}                                                  \tag{G4}
\]
这给出 [#320 Arc (3)](../physical-subarc320/Arc.md) 所用的移位节点几何。此处没有用该稿在 \(N=\Delta Y\) 大时的衰减率。

## 1　放大后的全纯极限

令 \(S=Y^{3/2}\)，以任意实角 \(\theta\) 为中心，只对截断和作复延拓
\[
 H_Y(z)=\sum_{|k|\le Y^2}g_Y(k)e^{2\pi i k(\theta+z/S)}-E_Y .
\]
在实轴上它和 \(G_{\theta+z/S}(Y)-E_Y\) 一致相差 \(O(e^{-cY})\)。在 \(|\Im z|\le R\) 上，按 \(n\le|k|/S<n+1\) 分组，(G1) 给
\[
 |H_Y(z)|\le |E_Y|+C\sum_{n\ge0}e^{-cn^2+2\pi R(n+1)} .
\]
非空组有 \(n\le\sqrt Y\)，首组用总变差，\(|E_Y|\) 由 (G1)–(G2) 有界。故任意子列还能取子列在每个紧集一致趋于整函数。特别地，周数改动 \(o(S^{-1})\) 只改变原实读数 \(o(1)\)。截尾前的 (G1) 在 \(Y^2\) 后封顶，未假定原级数有复角收敛带。

## 2　从较大分母端向外构造一段节点

由 \(G_{-\theta}=\overline{G_\theta}\) 和 \(E_Y\) 实，取 \(0<\theta\le1/2\)。它在晚层不可能是 \(Q\) 阶 Farey 节点。取夹住它的两个相邻节点，按分母从小到大记为 \(\alpha=p/q,\ \beta=b/r\)。则
\[
 |qb-pr|=1,\qquad q+r>Q,\qquad r>Y/(2d).
\]
确实，对于左端 \(u/v\)，取最大的 \(s\le Q\) 使 \(us\equiv-1\bmod v\)，则 \(s+v>Q\)。置 \(w=(us+1)/v\)，任一中间分数 \(h/k\) 有 \(k=(hv-uk)s+(wk-hs)v\ge s+v\)，故右端正是 \(w/s\)。零点的第一格止于 \(1/Q\)，且 \(Y/Q\to d<1+\epsilon\)，所以 \(q\ge2\)。因 \(1/2\) 是节点，有 \(\alpha\in(0,1/2]\)。

记 \(u_Y=S|\theta-\beta|\)。我们证明
\[
             u_Y\longrightarrow\infty .                         \tag{G5}
\]
若有界子列，取其上 \(H_Y\to H\)，\(S(\beta-\theta)\to z_0\)，并固定 \(\sigma=qb-pr\in\{-1,1\}\)。由 (G3) 有 \(|H(0)|\ge\delta\)，由 (G2) 有 \(H(z_0)=0\)。因此 \(z_0\ne0\)。由
\[
                 u_Y\le S|\beta-\alpha|=S/(qr)
\]
得 \(q=O(\sqrt Y)\)，故 \(r/q\to\infty\)。

在 \(\beta\) 外侧取
\[
 f_n=\frac{b-np}{r-nq},\qquad 0\le n\le L=\lfloor r/(2q)\rfloor .
\]
它们与 \(\alpha\) 的交叉行列式仍为 \(\sigma\)，都是最简分数，分母在 \([r/2,r]\)，可用 (G2)。直接算得
\[
 f_n-\beta=\frac{\sigma n}{r(r-nq)},\qquad
 |f_{n+1}-f_n|=\frac1{(r-nq)(r-(n+1)q)},\qquad
 \frac{|f_L-\beta|}{|\beta-\alpha|}=\frac{Lq}{r-Lq}\longrightarrow1 .
                                                               \tag{G6}
\]
所以在放大坐标中，这列点从 \(S(\beta-\theta)\) 沿 \(\sigma\) 方向至少走过 \(|z_0|/2\)，最大步长至多 \(4S/r^2=o(1)\)。每个 \(z_0+\sigma t\)，\(0<t<|z_0|/2\)，都是这列放大节点的极限。由 (G2) 与局部一致收敛，\(H\) 在此段恒为零。全纯唯一性给 \(H\equiv0\)，违反 \(|H(0)|\ge\delta\)。这证明 (G5)，且无须数整个放大窗口内的空隙。

由 \(u_Y\le S/(qr)\) 得 \(q=o(\sqrt Y)\)。又 \(r>Y/d-q\)，故
\[
 qY|\theta-\alpha|
   =\frac Yr-\frac q{\sqrt Y}u_Y
   <d+2d^2\frac qY-\frac q{\sqrt Y}u_Y .                        \tag{G7}
\]
这里用 \(dq/Y<1/2\)。右边低于 \(d\) 的余量除以 \(q/\sqrt Y\) 趋于无穷。

## 3　移位后取单个大分母端点

令 \(z=\theta+x/Y\)。由 \(q\ge2,\ d\le9/8,\ x=1+O(1/Y)\)，晚层
\[
                     1/3<Y(z-\alpha)<2 .
\]
取 \(\lfloor20Y\rfloor\) 阶 Farey 网中含 \(z\) 的闭格，若 \(z\) 恰是节点可取任一邻格。按分母从小到大记两端为 \(\rho=h/s,\ l/j\)。则 \(10Y<j\le20Y\)，且
\[
 Y|z-\rho|\le Y/(sj)<1/(10s).
\]
所以 \(\rho\ne\alpha\)，两最简分数的间距给
\[
        Y/(sq)\le Y|\rho-\alpha|<3,\qquad s>Y/(3q).
\]
取 \(\eta=l/j-x/Y\)，即有
\[
            |\eta-\theta|\le1/(sj)<3q/(10Y^2).
\]
在 (G7) 右边至多另付 \(3q^2/(10Y)=o(q/\sqrt Y)\)，仍严格小于 \(d\)。再用 §1 的实轴连续性及距离函数的 Lipschitz 界，得 (G4)。

若后续整格操作需 \(x,Y\) 有理，可在 (G3) 后、选网前逐层固定周数，依次按 [#319 Review §2 的 A2](../physical-coldgap319/Review.md) 的长边连续性及稍宽热迹控制下的热时连续性选相容有理近似。取误差使 \(\tau,v,G_\theta\) 改变均为 \(o(1)\)，\(E_Y\) 是有限和也只变 \(o(1)\)。预先略放宽紧段并缩小 \(\epsilon,\delta\) 即可。实际斜轴的选择只发生在近似以后的表上。

本页只把实高频的一致性问题归约到 (G4)。在该移位节点上仍需另证收敛，(G1)–(G2) 本身没有给出这一步。

## 4　有限复算

在本目录运行 `python3 -IB gridcheck.py`。标准库逐阶枚举 2 至 64 阶 Farey 网，核对 27,832 个相邻格、17,098 步向外构造。再用整数和非整数 \(Y\) 核对 5,357 个移位格，其中 4,893 个查询点在格内，356 个恰为小分母端，108 个恰为大分母端。对其中 1,074 个格另查 (G7) 和移位后的共同余量。有限复算不验证正规族极限、同史输入或节点上的物理读数。
