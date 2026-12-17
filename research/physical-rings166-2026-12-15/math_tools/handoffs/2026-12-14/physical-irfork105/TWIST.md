# 一个远离空间零角的条件算子范数上端

本页证明 [OPEN (58)](OPEN.md) 的前提，用 [R91 SHAPE](../../2026-12-13/physical-renorm91/SHAPE.md) 的**树规**行列式。如此可直接保留远离零角所付的指数，不把其他图的总加性误差与小概率比较。下面 \(N_*\) 指坏观测集，\(N\) 仍为原顶层编号。

## 1　空间真空角差

设 \(\omega(p)=2\operatorname{arsinh}(\sqrt{\Delta_s(p)}/2)\)，
\(\Delta_s(p)=\sum_{i=1}^3(2-2\cos p_i)\)。一致于整数 \(n\ge2\) 及三个主角 \(\phi\in[-\pi,\pi]^3\)，有
\[
     n\sum_{j\in(\mathbb Z/n)^3}
        \left[\omega((2\pi j+\phi)/n)-\omega(2\pi j/n)\right]
                       \ \ge\ c|\phi| .                            \tag{60}
\]
这里只需固定 \(|\phi|\ge c_\sigma>0\) 的严格正下端，但同一证明给线性量级。

事实上，作为 \(u=\Delta_s\) 的函数，导数为 \(1/\sqrt{u(u+4)}\)。用
\(t=\sin^2 x\) 后再令 \(z=\tan x\) 可验
\[
 \omega(u)=\int_0^\infty(1-e^{-su})\,b(s)\,ds,\qquad
 b(s)=\frac1{\pi s}\int_0^1\frac{e^{-4st}}{\sqrt{t(1-t)}}\,dt
                    \ge c s^{-3/2}\quad(s\ge1).
\]
下端限制在 \(t\le1/(4s)\)。\(e^{-s\Delta_s(p)}\) 的 Fourier 系数 \(p_s(l)\) 非负，恰为三对独立参数 \(s\) 的 Poisson 差取 \(l\in\mathbb Z^3\) 的概率。对 \(s\ge1,\ |l|\le\sqrt s\)，有 \(p_s(l)\ge c s^{-3/2}\)。逐坐标可将一项 Poisson 数取在 \([s,s+\sqrt s]\) 中，另一项按符号加所需的非负差。各数都在 \([s,s+2\sqrt s]\)，Stirling 公式给每种取值的概率至少 \(c/\sqrt s\)，求和得证。因而对 \(l\ne0\)
\[
              -\widehat\omega(l)
                  =\int_0^\infty b(s)p_s(l)\,ds\ge c |l|^{-4}
\]
由区间 \([|l|^2,2|l|^2]\) 即足。上述非零系数绝对可和，因为总和等于
\(\int b(s)(1-p_s(0))\,ds=\int\omega(p)\,dp/(2\pi)^3<\infty\)。故 (60) 左端至少为
\(c\sum_{l\ne0}(1-\cos(l\cdot\phi))|l|^{-4}\)。
若 \(|\phi|\) 小，取 \(1\le |l|\le1/|\phi|\)，用 \(1-\cos t\ge c t^2\) 及球对坐标变号、置换的对称性，得到
\(c|\phi|^2\sum |l|^{-2}\ge c'|\phi|\)。
远处只取三个单位向量。这也是 [R104 曲率 §13.1](../physical-curvature104/README.md) 的空间真空惩罚在极限前的版本。

## 2　树规时保留一个真实空间角条件

采用 [GAP](GAP.md) 的原立方格及 \(h,\ell,n\)。预先选 \(8\mid R\)，令
\(r=\lceil\ell^2\rceil\)，\(T_r=rn\)，\(V_r=n^3 T_r\)。
采用 SHAPE §1 的辅助积分 \(Z_r\)，在一条指定时间片上从同一点沿三个坐标正绕整圈，积记 \(H_i\)。对固定充分小 \(\sigma>0\)，令
\[
  N_*=\{\max_{i=1,2,3}\|\operatorname{Ad}H_i-I\|_{\rm op}\ge\sigma\},
                          \qquad V_*=N_*^c .
\]
记 \(Z_r(N_*)\) 为加此单个指示后的积分。则
\[
        \log Z_r(N_*)\le r B_n^* - c\sigma r+o(r),                 \tag{61}
\]
\(B_n^*\) 是 SHAPE §4 的同一个标量，常数 \(c>0\) 与 \(\sigma\) 无关，此处先固定 \(\sigma\) 再取极限。若积分为零自动成立。

用时间平移使指定根位于原点。按 [TORUS §1](../../2026-12-13/physical-renorm91/TORUS.md) 和 SHAPE §5，先对四个实际圈固定，作树规积分。树和矩形估计只将最大边长换成 \(T_r\)。由于保留域中所有面距单位至多 \(C\epsilon n^5\)，四个伴随圈的交换子范数至多 \(\epsilon T_r^C\)。按 [DET §5](../../2026-12-13/physical-renorm91/DET.md)，可取四个同时对角的酉近似，逐个误差至多 \(C(\epsilon T_r^C)^{1/8}\)。这在取固定 \(\sigma\) 后小于 \(\sigma/2\)。因此 \(D\) 条颜色角 \(\theta^a\) 中至少有一条满足 \(|\theta^a_s|\ge\sigma/2\)。这里 \(D=\dim G\)。树规后 \(H_i\) 是保留的根圈本身。后面丢去仿射平方最小值并扩大横向积分域，不会改变此限制。

具体地，按 TORUS (I7) 原证明，取
\(c_0=\log j_0+(D/2)\log(2\pi\epsilon^2)\)，则
\[
 \log Z_r(N_*)\le
  (3V_r-3)c_0+
     \sup_{\max_a|\theta^a_s|\ge\sigma/2}
                 \sum_{a=1}^D\Sigma_{n,T_r}^{\theta^a}(f)
                                      +O(\log(T_r y))+o(1).
\]
树的可逆性及秩比较只要求 \(T_r\) 多项式界，误差由
\(\epsilon^\xi T_r^C=o(1)\) 支付。每个扭角均固定删 \((j,l)=(0,0)\)。沿 SHAPE §5，\(f+\log\Delta\) 的格和减体积项至多
\(Cr y^C(1+\log n)/n=o(r)\)。时间乘积中 \(j=0\) 的去模项至多 \(-T_r\omega(\theta_s/n)+O(1)\)，其余热和 \(O(e^{-c'r})\)，都一致于角。因此每色
\[
  \Sigma_{n,T_r}^{\theta}(f)\le
     V_r\int f-r C_n
       -T_r\sum_j\{\omega((2\pi j+\theta_s)/n)-\omega(2\pi j/n)\}
       +o(r).
\]
这里 \(C_n\) 的定义与 SHAPE 完全相同。用 (60) 保留那一条颜色的代价，其余用非负，且 \(c_0=O(\ell)=o(r)\)，即 (61)。全过程只用辅助格上原有的健康域，未将原真实热迹延拓至 \(r\) 倍时间。

## 3　观测算子

真原圆上加同一层 \(m\) 的两条对径全空间读带，中心为 \(L/4,3L/4\)。宽度取 [R91 DIAGONAL §2](../../2026-12-13/physical-renorm91/DIAGONAL.md) 的 \(\lceil(1+\log x_m)^8\rceil\) 或更大的固定 \(\ell\) 幂，\(n=\ell^{A_0+o(1)}\) 中 \(A_0\) 再取充分大。按该页读锥可从两段长 \(a\) 原路径分别独立读取，\(a(1+\log A)/L=o(1)\)。令 \(N_*,V_*\) 按带中心的空间圈计算，\(H_{\rm obs}\) 为真实带联合密度的逐点平方根核，\(H_0\) 用 \(Z_1\) 的辅助权。

按 [MOMENTS (M1)–(M2)](../../2026-12-13/physical-renorm91/MOMENTS.md)，先在两个端点都加 \(1_{N_*}\)。误差核的 Hilbert–Schmidt 上端乘 \(\sqrt B\) 仍趋零，其余非负核按点支配。辅助核有
\[
 \|1_{N_*}H_0 1_{N_*}\|_{\rm op}^{2r}
    \le\operatorname{Tr}[(1_{N_*}H_0 1_{N_*})^{2r}]
    \le Z_r(N_*)/Z_1^{\,r}.
\]
第二式在正反环乘积开方后用 Cauchy，保留所有 \(2r\) 条带的指示，方向倒序只置换这些指示，最后只留一条即可。按 SHAPE (A3) 及 MOMENTS (A10)，在原格 \(N\) 对每个 \(h\) 充分大后，
\(Z_1=e^{B_n^*}B(1+o(1))\)。
由 (61) 确得
\[
       \boxed{\quad
       \sqrt B\|1_{N_*}H_{\rm obs}1_{N_*}\|_{\rm op}
                  \le e^{-c\sigma/2}+o(1)<1-c_\sigma .
               \quad}                                              \tag{62}
\]
这给出 OPEN (58)。这里 \(c_\sigma\) 可取任意小于 \(1-e^{-c\sigma/2}\) 的固定正数。对于其他布局或远离小盒的物理长度，(62) 没有给出相同的常数。
