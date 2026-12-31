# 内档合成一个角，去掉双对数损失

本页在 [G1](Growing.md) 中把尺度进一步改为
\[
 \boxed{\quad H=\sqrt\ell,\qquad N=(L\ell^{3/2}/\rho)^{1/4}.\quad}
 \tag{G29}
\]
局部检验、固定只数承担正比例及单盒 G2 三种结论均沿用，\(c,\eta\) 可重取。相对 AJ1、WC1 固定预算的单盒半边放大 \(\ell^{1/8}\)。沿 G3–5、G8–10 重新取 \(D,d\)。G9 同时对每个二幂 \(d\le a\le D\) 作相应半径的矩形检验，右边改为 \(C_p a^2\)。这只是额外 \(O(\ell)\) 次普通圆并界。小 \(D_*\) 分支不变。

## 1　按角的大小给每层增量选半径

写 \(J=\log_2(D/d)=O(1+\log\ell)\)，\(a_j=2^{-j}D\) 对 \(0\le j\le J\)。令 \(t_{-1}=0\)，
\[
 t_j=C_1\sqrt{c(j+1)/\ell}\quad(0\le j<J),\qquad
 t_J=\gamma=C_1\sqrt c,\qquad
 A_j=P_{t_j}(\Im g)-P_{t_{j-1}}(\Im g).
 \tag{G30}
\]
若 \(J=0\)，只有 \(A_0=P_\gamma(\Im g)\)。记 \(\delta_j=t_j-t_{j-1}\)，则 \(\sum_j\delta_j=\gamma\)，且 \(j<J\) 时 \(\delta_j\le C_1\sqrt{c/\ell}\)。各增量均为共轭等变收缩，模不超过 \(\delta_j\)。用 G5 取 \(u=j\ge1\)，第零项直接用 \(m_Q\)，有
\[
 m_j=\sum_Q|A_j|^2\le C n^2(c/\ell)e^{-6j},\qquad
 \sqrt{\rho m_j}/a_j\le C\sqrt c\,(2e^{-3})^j.                    \tag{G31}
\]
另有 G7 末行的 \(\mu=o(1)\)，由 \(\rho n^2\le C\sqrt{\beta}\ell^{3/4}\) 可知。写
\[
 \mathcal H_j=(a_j/d)^2,\qquad b_j=\rho E+\delta_j,\qquad
 v=\rho m_Q/n^2 .
\]
关键是以下可求和的估计
\[
 \sum_{j=0}^J
 \left(\sqrt{\mathcal H_j(b_j+v)}
            +\mathcal H_j\delta_j+\sqrt{\rho m_j}/a_j\right)
             \le C c^{1/4}.
 \tag{G32}
\]
对 \(j<J\)，\(\mathcal H_j\le C\sqrt\ell\,4^{-j}\)，\(b_j+v\le C\sqrt{c/\ell}\)。故第一种平方根至多 \(C c^{1/4}2^{-j}\)，第二项至多 \(C\sqrt c\,4^{-j}\)。末层 \(\mathcal H_J=1\) 直接估。这里每档仅用 \(\rho E\) 的共同上端，无需错误地重复使用全体角的平方质量。

## 2　内档先求和再过弧

**只用一根总速度。** 给 \(c_{\rm ctrl},g\) 后，以每个 \(A_j\) 和 \(a_j\) 构造 [Fields §3](Fields.md) 的速度 \(D_l^{(j)}\)，只把
\[
 D_l^{\rm tot}=\sum_jD_l^{(j)}
 \tag{G33}
\]
用于 \(e^{zD_l^{\rm tot}}U_l\) 的原键换元。墙缝实际测试速度是 \(\chi P_\gamma(\Im g)\)。没有连续复合多个指数换元。对同一 \(r\)，IA7 的 \(X_r\) 是 \(A_r\) 的线性函数，帽、搬运、平均也都线性。所有场使用同一 \(Q,\chi\) 和同一帽档约定，角场在所有需要的深度都可事先算好。因 \(\zeta_{a_j}=1\) 在 \(d/3\) 内，总速度在那里恰是全角 \(A=P_\gamma(\Im g)\) 的速度。这里“全角”只指半径 \(\gamma\) 的投影，实际配对始终是原 \(g\)。

在混合面一阶项的每份中取出 \(\zeta_d\) 部分再合计，所得是这个全角用 \(\zeta_d\) 的混合面一阶项。其余混合面按各 \(j\) 用 [G15](Flux.md) 并加总，G32 给总误差 \(C_p c^{1/4}\)。接缝混合面只对合成角付一次。内档比较沿 [G21–25](Proof.md) 取 \(A=P_\gamma(\Im g)\)，\(b=\rho E+\gamma\)。特别 G12、G14 只在深度 \(C d\) 内对合成角用一次，内档 G22–24 的总误差同样只付一次。此时用 G25 的球投影式即够，G26 和多个切向截断误差均无需逐层相加。

纯法向一阶项也对速度线性。距根小于 \(d/8\) 的面只用合成角，沿 [G14–15](Flux.md) 之前的内档计数付一次，总费为 \(C_p\sqrt{\rho E+\gamma+v}\)，共同轴系数 \(d\eta\) 为零。其余面逐 \(j\) 估，协变差在 \(s\ge d/16\) 用 G14 末行、G15 的几何求和，遇到 \(s\le d\) 的固定数邻档也用相同的逐档上端。共同轴项在每层的外带用 G16–18，上端为
\[
 C_p\left[\sqrt{\mathcal H_j b_j}+
       \mathcal H_j\delta_j+\sqrt{\rho m_j}/a_j\right].
\]
相邻前缀多一圈的误差同样由 \(C_p\mathcal H_j\delta_j\) 控制。G32 给合计 \(C_p c^{1/4}\)。两端各自的实际一阶项均已处理，于是 G20 成立，右边取合成角的单个 \(\mathcal J\)。

## 3　段费用和二阶上端

\(s\le d/32\) 与过 \(\gamma\) 的角尾均只付一次。对 \(d/32<s\le n/64\) 取墙差数组的带权二范，数组指标含 \(s,r,q\)、两方向及各点。用 G30 的望远镜和 Minkowski，不在平方和前乘 \(J\)。第 \(j\) 份的 \(s>a_j/32\) 部分二范由 \(C\sqrt{\rho m_j}/a_j\) 支付。剩余部分由 G13 和 IS14 上端为
\[
 C_p\sqrt{b_j(1+\log\mathcal H_j)+\delta_j^2\mathcal H_j}
 \le C_p\left(\sqrt{\mathcal H_j b_j}+\mathcal H_j\delta_j\right).
\]
使用的二范平方是归一化后的长条费用。故 G32 使外档费用至多 \(C_p\sqrt c\)，G10 另付 \(s>n/64\)。得到 G27，右边改为合成角的单个 \(\mathcal J\)。

G19 还需对总速度真二阶导数成立。在 \(r<d/8\) 只看合成角，按 G14 内档及 RB17 各付一次。在其余各面，先在同一首点标架把每份共轴近似相加。对总速度的面绕行一阶和与逐边偏差，取各份一阶和及偏差的三角上端即可。为避免把不同方向误认成同一根轴，还需处理不同截断的角场非交换。下面给出直接验证。

写 \(h_l=(df)_l\)，在一个外档面上选首点 \(p\)，令
\[
                 B(p)=\sum_j\zeta_{a_j}(r(p))\,\chi U_j(p).
\]
\(U_j(p)\) 是第 \(j\) 个 IS2 的平均角。每条正向法向边的搬回总速度以同一虚向量 \(h_l B(p)\) 近似，逆向按相应负号。切向边的 \(h_l=0\)。同一面四项的 \(h_l\) 有向和为零，故这个共同轴参考指数正好相消。每份给此近似造成的偏差由两类真实协变梯度乘 \(C/s\)、前缀绕行的 \(C\delta_j |1-P_f|/s\)，以及
\(C a_j^{-2}|U_j(p)|\mathbf1_{s\asymp a_j}\)
支付，最后一项是将 \(\zeta_{a_j}\) 从边尾移到首点。切向 \(\chi\) 变化已在 G14 中。只计 \(d/16\le s\le C a_j\)，固定数的临界格点按同一帽约定延伸即可。由 G14、G8 及 \(\|U_j(p)\|_2\le\sqrt{m_j}\)，这些偏差在面上取乘 \(\rho\) 的计数二范，至多
\[
 C_p\left[\sqrt{\mathcal H_j(b_j+v)}+\mathcal H_j\delta_j+
                     \sqrt{\rho m_j}/a_j\right].
\]
对 \(M_f\sqrt{v_f}\) 的相同二范直接用 \(C_p\delta_j\sqrt{\mathcal H_j}\)。Minkowski 和 G32 后可对共同轴使用 RB17，因而有 G19。此处没有从各分量的二阶导数界直接断言相加后的二阶导数有界。

## 4　总换元的行列式与两端概率

即使仅用 IS15 的逐行估计也已足够。对每个内场活动键 \(l\) 提出正向等距块后，扰动块矩阵 \(\mathcal N\) 满足
\[
 \sum_q\|\mathcal N_{lq}\|\le \omega_l,\quad
 \omega_l=C|z|\sum_{j:\,l\ {\rm 在第}\ j\ {\rm 份作用域}}\delta_j,
 \quad
 \max_l\omega_l\le C|z|\gamma,\quad
 \sum_l\omega_l\le C|z| n^2\sum_j a_j^2\delta_j
                 \le C |z| L\sqrt c .                            \tag{G34}
\]
末步用 \(n^2d^2\le L\) 和 G32 证明中的第二种几何和。活动域指可能有非零速度的边，无需把仅供读取的边列为非零行。压缩给双射。对 \(h\ge1\)，固定首行后沿闭路取块范上端，
\(|\operatorname{tr}\mathcal N^h|\le3(\max_l\omega_l)^{h-1}\sum_l\omega_l\)。
取 \(c\) 足够小即得 \(|\log J_z|\le C|z|L\sqrt c\)。G28 的单场 WD1 无需假定对非线性叠加直接相加。

G20、合成角的 G27 先给所需正导数门槛，再缩小 \(c\) 吞掉 G34 的 Jacobian，按 [Proof §3](Proof.md) 同一端点概率顺序和 WA3 原词收尾。没有选择新的中点表。G29 保留 [原稿限制与全部反查](Growing.md)，尚无对不满足 G1 局部条件的任意弥散高费用配对的一致删失。
