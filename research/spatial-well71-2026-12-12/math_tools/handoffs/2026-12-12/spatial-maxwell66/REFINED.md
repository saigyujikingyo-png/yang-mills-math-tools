# 在边长正比于裸参数平方根处选择正交规范

取 [TRANSPORT](TRANSPORT.md) 的四个偶周期 \(l_i\in[m,2m]\)，\(m\) 为充分大的二幂，\(N=\prod l_i\)。沿用 [SHELLS](SHELLS.md) 的扭转几何与各范数约定，但现在取
\[
            \tau=\beta^{-1/2},\quad 0<\alpha<1/2,\quad
            \eta_s=\tau(m/s)^\alpha,\qquad m\tau\le c_G.            \tag{59}
\]
\(\alpha\) 可以固定为 \(1/4\)，\(c_G\) 在选有限图后固定，足够小。本页证明第62轮所需的内部覆盖，取消 (34) 中的对数限制。

## 1　用 (52) 代替面积估计

在同一原概率至少 \(1/2\) 的事件上，
\[
 \begin{split}
 \|I-W_{u,v}\|&\le C\tau\sqrt{\max(u,v)\log(2m)},\\
 \sum_{i<j}\sum_{s\le m\ {\rm 二进}}
        s^{-2}\|D_{ij,s}\|_{8,\mathrm{av}}^2&\le C\tau^2.            \tag{60}
 \end{split}
\]
范围同 (35)。的确，两个边长均在本方向半周期以内时，旁向周期满足 (52) 的要求。取 \(p=\lceil C'\log(2m)\rceil\)，由 Markov 及 \(O(m^6)\) 个矩形的并集得到第一式，失败率不超过 \(1/4\)。第二式用 \(p=4\)、对格点求和及 Jensen，每个尺度贡献的期望为 \(O(1/(\beta s))\)。较大矩形每方向只需分成有界个子段，求积时共边抵消，连接路径只带来酉共轭。对第二式取 Markov。

对任一 \(1\le s\le 32m\)，有
\[
      \sqrt{s\log(2m)}\log(2s)\le C_\alpha s(m/s)^\alpha.
\]
用 \(\sqrt{\log(2m)}\le C_\alpha m^\alpha\) 和
\(s^{-1/2+\alpha}\log(2s)\le C_\alpha\) 即可。指定尺度的至多固定个矩形换序因而只付 \(C s\eta_s\)。粗点至任意点的两条逐级路在每个二进尺度只有固定段数。与长度 \(t\le s\) 段相交的更短段有 \(O(\log(2t))\) 个，每次付 \(C\tau\sqrt{t\log(2m)}\)。对 \(t\le s\) 二进求和，代价仍是 \(C s\eta_s\)。这包括一长一短的交换，未把较短边长换成零。

## 2　逐步替换

在 [TRANSPORT §2](TRANSPORT.md) 的同一投影插值中，
\[
 E_{s/2}\le(1+C(E_s+s\eta_s))(E_s/2+Cs\eta_s),\qquad
                         E_s\le C_\alpha s\eta_s .
\]
把第一式除以 \(s/2\)，向上按二进求和用
\(\sum_{t\ge s}\eta_t\le C_\alpha\eta_s\)，乘法误差由
\(\sum_s s\eta_s\le C_\alpha m\tau\) 吸收。由上节的逐级路交换，(36) 右端换成 \(Cu\eta_u\)。因此 (37) 的全盒费用为 \(Cm\tau\)，(38) 的任意直段费用为 \(C_a u\eta_u\)。常值背景的交换子付 \(C_a\tau/m\)。回到周期时的分割误差为 \(C_a u\tau\)，在 \(u\le m\) 时也符合此界。

对 \(U(t)=e^{t z}e^{b^0}\) 做 (39)–(40) 的同一路径插值。直路中分每层的二次余项总额，至多为常数乘
\(s^2\eta_s^2 2^{-j(1-2\alpha)}\)。于是
\[
 \|I-W_{ij,s,s}(U(t))\|\le D_{ij,s}(x)+C_a s^2(\eta_s^2+\tau/m),
 \qquad
 \|U_i(t;x,l_i)-e^{l_i b_i^0}\|\le C_a m\tau .                       \tag{61}
\]
第二式同样在提出 \(a_i\) 后使用。这里 \(\alpha<1/2\) 保证和有限，并且
\[
            \sum_{s\le m\ {\rm 二进}} s^2(\eta_s^2+\tau/m)^2
                      \le C_\alpha(m^2\tau^4+\tau^2)\le C_\alpha'\tau^2 .
\]

最后 (41)、(42) 是固定扭转图内的确定性估计。以 (60)、(61) 代入，[SHELLS (43)、(44)](SHELLS.md) 同时变为
\[
      Y\le C_a m\tau+C_a(Y+d_a)^2,\qquad
      m\max_i|b_i(t)|\le d_a/4+C_a(m\tau+Y).
\]
沿用该文的选择次序，先在每张固定图内选择小半径，再取有限覆盖，最后缩小 \(c_G\)。这就给出 \(\|y\|_4<\delta_a/2,\ m\max|b_i(t)|<d_a/2\) 的同一连续选规。全程没有假定短圆热迹已小。
