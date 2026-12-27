# 从未来一层反查段末的两温度差

仍用[原稿 (1)](../physical-odd110/README.md) 的段列和无严格初值的反设。记 \(t=s+N\ell,\ \alpha(t)=\log(K_t(1)/K_t(2))\)。则
\[
 \boxed{\displaystyle \liminf\frac{-\log\alpha(t)}{N\ell}
                                 \ge\frac45 .}                      \tag{E1}
\]
允许 \(-\log0=+\infty\)。[原压强补篇](../physical-odd110/PRESSURE.md) 的 \(1/2\) 来自同一层上的计数。这里在稍后的一层分离两张表的首根，把一个**包含零频率**的计数窗送回已测段末。只在段末使用绝对二阶矩。

还有对 \(8/5\) 以后的实尺度估计。任取固定 \(0<d<8/5,\ 0<\xi<4/5\)，有
\[
 \boxed{\displaystyle
 \liminf\ \inf_{dN\le v\le(12/5-\xi)N}
 \frac{\min\{\log W(s+v\ell),-\log b(s+v\ell)\}
                 -\ell\min\{v,(24/5)N-2v\}}{N\ell}\ \ge0 .}      \tag{E2}
\]
进一步，令 \(x_v=s+v\ell\)。对每个固定 \(0<\xi<1/5\)，还有
\[
 \boxed{\displaystyle
    \alpha(x_v)+|Y(x_v)-Y(t)|
         \le 2^{\,4(v-N)-(4/5)N+o(N)}
       \qquad(N\le v\le(6/5-\xi)N).}                              \tag{E8}
\]
压强单独有更强的下界，对每个固定 \(0<d<1\)，
\[
 \boxed{\displaystyle
 -\log b(x_v)\ge
  \ell\min\{5v/2,\ 4N-3v/2,\ 24N/5-2v\}-o(N)
                \qquad(dN\le v\le 12N/5).}                       \tag{E9}
\]
这些式子都不要求获知未来的 \(Q\) 或 \(Y\)。其中 (E8) 控制热秩的对数变化，仍允许 \(D\) 在该段达到线性高度。

## 1　含零的短时计数

采用[小窗 (F1)](../physical-odd110/FILTER.md) 的 \(F,G,B,c\)，取固定 \(0<\sigma<1/10\)。写 \(C_F(u)=\#\{\nu_i\le u\}\)，\(C_G\) 同理，包括全部负频率、零频率和重数。若
\[
      B^{-5/6}\le q\le B^{1-\sigma},\qquad
      \Delta=B^{-\sigma/8},
\]
则充分大的 \(B\) 上有
\[
 C_F(q)\le(1+e^{-B^{1/30}})C_G(q(1+\Delta))+e^{-B^{1/30}} .        \tag{E3}
\]
常数可依赖 \(\sigma,c\)，与两表无关。

**证明。** 取原稿 (F3) 的 \(L=\lfloor\delta B\rfloor\) 及概率核 \(K_*\)。设 \(r=B^{-9/10},\ z=e^{-(\nu+r)/L},\ \phi(\nu)=\arccos(2z-1)\)。以
\[
       [-\phi(q(1+\Delta/2)),\,\phi(q(1+\Delta/2))]
\]
的圆指示函数与 \(K_*\) 卷积，在 \(\phi(\nu)\) 处写成 \(U(z)\)。没有在零端截掉任何根。原稿的次数 \(L\)、系数绝对和 \(e^{C L}\)、\(0\le U\le1\) 仍成立。单一过渡位置 \(\nu\asymp q\) 满足 \(\phi'(\nu)\asymp1/\sqrt{Lq}\)，这是因为 \(q/L\to0,\ r/q\to0\) 一致。于是窗内 \(1-U\) 和外扩窗外的 \(U\) 至多
\[
       C L\exp(-c_1\Delta\sqrt{Lq}/\log L).
\]
最低幂 \(1/12-\sigma/8>1/25\)，同时 \(\Delta\sqrt{Lq}/q\gtrsim B^{3\sigma/8}\)。对 \(C_2q\le\nu\le L^{1-\sigma/4}\) 且 \(C_2\) 充分大，角距至少 \(c_2\sqrt{\nu/L}\)，故可删去该误差指数中的 \(\Delta\) 并将 \(q\) 换成 \(\nu\)。在这一段 \(\sqrt{L\nu}/\nu\ge L^{\sigma/8}\)。

取 \(J=\lfloor L^{1-\sigma/2}\rfloor\)，改用
\[
      P(z)=U(z)\sum_{k=0}^J\binom Lk(1-z)^k z^{L-k}.
\]
在 \(\nu\le q\)，\(L(1-z)\le q+r=o(J)\)，省掉的尾和至多 \(\exp(-c_\sigma J\log L)\)。在 \(\nu\ge L^{1-\sigma/4}\)，所保留的和至多
\[
       \exp(CJ\log L-(1-J/L)(\nu+r))\le e^{-\nu/2}.
\]
合起来，窗内 \(P\ge1-e^{-B^{1/25}}\)，外扩窗外 \(P\le e^{-B^{1/25}-\nu/4}\)。非零幂次介于 \(L-J\) 和 \(2L\) 之间，故所有时长仍在 \([1/2,2]\)，系数绝对和 \(\le e^{C' L}\)。先固定 \(\delta\) 使 \(C'\delta<c/2\)，再取 \(B\) 大。按 (F1) 逐幂比较，窗外以 \(G(1/4)\le e^{B^{1/1000}}\) 吸收，得到 (E3)。这里 \(\nu<0\) 已被平移到 \(z\le1\) 内的接受区。

## 2　未来一层必须有很多根

固定 \(0<\epsilon<1/100\)，令
\[
 \kappa=1-\epsilon,\quad
 n=\left\lfloor\frac{4N}{4-\kappa(3/2-2\epsilon)}\right\rfloor,\quad
 B_i=2^{\kappa i},\quad B=B_n,\quad
 h=B^{-1/2+\epsilon},\quad q_i=16^{i-N}h \quad(N\le i\le n).
\]
于是 \(1<n/N<8/5\) 且与 \(8/5\) 留有固定余量，\(q_n\asymp B^{1-\epsilon}\)。对每个 \(N\le i\le n\)，
\[
 F_i(v)=Z_i(v;1,1,1)=\sum e^{v\lambda_{ik}},\qquad
 G_i(v)=Z_i(v/8;2,2,2)=\sum e^{v\mu_{ik}}.
\]
由[原稿 (6)–(8)、(12)](../physical-odd110/README.md) 取充分接近一的固定 \(\kappa'>\kappa\)，首次跌破层在 \(n\) 之后。以原稿 (5) 的 \(M=e^{o(N)}\)，所有所需固定正紧盒都满足
\[
   W_i\ge2^{\kappa'i},\quad
   a_i(S)\le C_I M^2 2^{-\kappa'i},\quad
   \log Z_i(v;S)\le C_I M .                                      \tag{E4}
\]
仅用 \(F_n,G_n\) 的三次半移与 P3，记 \(b=b(x_n)>0\)，得
\[
  \max\lambda_{nk}=b,\qquad \max\mu_{nk}\le3b/4,\qquad
  \sup_{1\le v\le4}|F_n(v)-G_n(v)|\le e^{-c B}.
\]
由[立方验收逆否 (I)](../../2026-12-14/physical-areaaudit106/README.md)，\(b\ge c F_n(1)^{-9}\)，故 \(\log(1/b)\le B^{o(1)}\)。

令 \(I=\{k:\mu_{nk}\ge-q_n\}\)。必有
\[
                   |I|> B^{1-3\epsilon/2}                         \tag{E5}
\]
于充分长段上成立。否则取 \(L_0=\lfloor B\rfloor,\ z_w=e^{w/L_0}\) 与
\[
              P(z)=\prod_{k\in I}
                 \left(\frac{z-z_{\mu_{nk}}}{z_b-z_{\mu_{nk}}}\right)^2 .
\]
各分母至少 \(b/(4L_0)\)，各分子系数绝对和有固定上端。故
\[
   \deg P=2|I|< L_0,\qquad
   \log\|P\|_1\le C |I|\log(C L_0/b)
                \le B^{1-3\epsilon/2+o(1)}=o(q_n).
\]
在 \(1+k/L_0\) 逐幂比较，用 \(P\ge0,\ P(z_b)=1\)，得到
\[
 1\le\sum_j e^{\lambda_{nj}}P(z_{\lambda_{nj}})
   \le e^{-c B}\|P\|_1
       +\|P\|_1 e^{-q_n/2}G_n(1/2)=o(1),
\]
矛盾。此处的关键是 \(q_n\) 本身足以吸收消根多项式的全局系数。没有假设后来的谱仍有原段的二阶矩上界。

## 3　回传到段末

对 \(i=n,\dots,N+1\)，比较 \(G_i(v)\) 与 \(G_{i-1}(16v)\)。从空间 \((2,2,2)\)、时间 \(v/8\) 出发，三次半移后是同层的 \((1,1,1)\)、时间 \(v\)，也就是 \(G_{i-1}(16v)\)。在 \(1/2\le v\le2\)，所有去缝只涉及固定正紧盒，故 (E4) 给差的上端 \(e^{-c B_i}\)。在时间 \(1/4\) 两表对数迹至多 \(C M\)，两表频率 \(-\mu_{ik},-16\mu_{i-1,k}\ge-C M^2 2^{-\kappa'i}\)，满足 (F1)。

取 \(\sigma=\epsilon/2\)。在整个回传段上
\[
              B_i^{-5/6}\le q_i,\qquad 2q_i\le B_i^{1-\sigma}.
\]
下端只需在 \(i=N\) 核对，因 \((1/2-\epsilon)n/N<4/5<5/6\)。上端只需在 \(i=n\) 核对，因 \(q_i/B_i^{1-\sigma}\) 递增且 \(q_n\asymp B^{1-\epsilon}\)。用 (E3) 逐层回传，阈值每步除以 16 再乘 \(1+B_i^{-\sigma/8}\)。这些后乘子的积为 \(1+o(1)\)，小于二。计数倍率之积亦趋于一，加项之和趋于零。由 (E5) 得
\[
        \#\{k:\mu_{Nk}\ge-2h\}\ \ge \tfrac12 B^{1-3\epsilon/2}.    \tag{E6}
\]
只传总重数，未假设不同根在回传时保持不同。

此时才在 \(N\) 层使用[压强补篇 (P3)](../physical-odd110/PRESSURE.md) 的单份减法，记中心为 \(c_0\)。若 \(c_0\le-3h\)，则 (E6) 中每一根都有 \(\mu_{Nk}-c_0\ge h\)，所以
\[
    \#\{k:\mu_{Nk}\ge-2h\}
       \le h^{-2}\sum_k(\mu_{Nk}-c_0)^2 e^{\mu_{Nk}-c_0}
       \le B^{1-2\epsilon+o(1)},
\]
与 (E6) 冲突。于是 \(c_0>-3h\)。由同篇末段
\[
     b(t)-\alpha(t)=c_0+O(e^{o(N)}/H),\qquad
     H\ge 2^{(8/5-o(1))N}.
\]
又由 (E4) 在 \(N\) 层给 \(b(t)=o(h)\)。故 \(\alpha(t)\le(3+o(1))h\)，即
\[
   \liminf\frac{-\log\alpha(t)}{N\ell}\ge
       \frac{4\kappa(1/2-\epsilon)}{4-\kappa(3/2-2\epsilon)} .
\]
固定 \(\epsilon\) 先取段列极限，再送 \(\epsilon\downarrow0\) 得 (E1)。

## 4　压强和奇能量再延长一段

对任意 \(x\) 和 \(d'\ge0\)，用[热压 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 依次放开三条边长 \(e^{d'}u\) 的空间边，每次用 \(u\) 对比并缩短旁观边，得
\[
                  b(x+d')\le3e^{2d'}b(x).                         \tag{E7}
\]
三次相加只出现一个固定因子三，不能逐层迭代这个因子。

任取充分小的固定 \(\eta>0\)，令 \(k=\lfloor(8/5-\eta)N\rfloor\)。由原稿 (2)，对每个固定整数 \(a\ge0\) 有
\[
       W_k\ge 2^{k-o(N)},\qquad b(x_{k-a})\le2^{-k+o(N)}.
\]
给定固定 \(\delta>0\)，由 R2 取充分小的固定左端 \(\tau>0\)，三次伸长后换单位，得到
\[
 W_{i+1}\ge 2^{-2-\delta}W_i-C_\delta b(x_{i-a})\qquad(i\ge k).
\]
这里选 \(2^{-a}\le\tau\)，倒倍率的主项是 \(2[(1-\tau)/(2-\tau)]^3\to1/4\)，旁观边留在 \([1,2]\)。将 (E7) 从 \(k-a\) 一次用到每个 \(i-a\)，代回递推，有
\[
 W_{k+l}\ge2^{k-(2+\delta)l-o(N)}
                   - C_\delta\, 2^{-k+2l+o(N)},\qquad
 b(x_{k+l})\le 3\,2^{-k+2l+o(N)}.
\]
在 \(k+l\le(12/5-\xi)N\) 上先固定 \(\xi>0\)，再取 \(\eta,\delta\) 充分小，首项一致压住减项。实数层的余量由 R2 和 (E7) 同样处理。因此先令 \(\eta,\delta\downarrow0\)，得到截至 \(12/5-\xi\) 的 (E2)。

在 \(v=12N/5\) 时主项对减项不再有严格的指数余量，故 (E2) 只对每个固定的 \(\xi>0\) 使用。压强单独由 (E7) 仍能给出该点的归一化下极限非负。

## 5　热秩到 \(6/5\) 以前保持不变至小误差

在 \(N\) 层用普通立方表 \(F_N\)，写 \(\nu_{ik}=-\lambda_{ik}\)，记 \(C_i(q)=\#\{k:\nu_{ik}\le q\}\)。[压强补篇 (P3)](../physical-odd110/PRESSURE.md) 由 (O7) 获得，完全相同的 (O7) 也适用于第一张表，故
\[
 \sum_k(\nu_{Nk}+c_0)^2e^{-\nu_{Nk}-c_0}\le e^{o(N)} .
\]
由 (E1)、同篇 \(b(t)-\alpha(t)=c_0+O(e^{o(N)}/H)\) 和 \(b(t)\le2^{-(5/2-o(1))N}\)，有 \(|c_0|\le2^{-4N/5+o(N)}\)。用 \(F_N(1)\ge2^{8N/5-o(N)}\) 和 Cauchy 不等式得到
\[
         \frac{\sum_k|\nu_{Nk}|e^{-\nu_{Nk}}}{F_N(1)}
                    \le 2^{-4N/5+o(N)} .                         \tag{E10}
\]

先取 \(N\le n\le(6/5-\xi)N\) 为整数，记 \(D_*=16^{n-N}\)。选固定 \(\kappa\) 满足 \(24/25<\kappa<1\)，使 (E4) 对此段以某个 \(\kappa'>\kappa\) 成立。取 \(q_*=2^{-4N/5}\)。对每个 \(q_*\le q\le N/D_*\)，沿 \(i=N+1,\dots,n\) 比较
\[
                 F_{i-1}(16v),\qquad F_i(v).
\]
此处先用旧表作为 (E3) 的左表。两表差由三次半移给出，(F1) 的其余上端来自 (E4)。在第 \(i\) 次比较中把上一步的计数阈值乘 16 再用 (E3)。这样得到
\[
         C_n(2D_*q)\ge(1-\delta_N)C_N(q)-\delta_N ,
                  \qquad 0\le\delta_N\le e^{-2^{cN}}              \tag{E11}
\]
对某个固定 \(c>0\) 一致成立。确实各步的阈值介于 \(q_*\) 和 \(2N\) 之间，前者大于 \(B_i^{-5/6}\)，后者小于 \(B_i^{1-\sigma}\)。外扩的累计倍率小于二，可用单调性放宽到二。\(n=N\) 时 (E11) 由单调性成立。

对任意有下端的正时可迹频率表，正数 \(a\) 给
\[
    \int_0^\infty a e^{-a q} C_N(q)\,dq
                =\sum_k e^{-a(\nu_{Nk})_+}.
\]
取 \(a=4D_*\) 并用 (E11)，由变量替换 \(u=2D_*q\)，
\[
 F_n(2)\ge \int_0^\infty 2e^{-2u}C_n(u)\,du
 \ \ge\ (1-\delta_N)\sum_k e^{-a(\nu_{Nk})_+}
       -C F_N(1)(D_*q_*+e^{-3N})-\delta_N.
\]
第一步把负频率根的热权减至一。第二步在缺少比较的两端用 \(C_N(q)\le e^qF_N(1)\)。右尾指数为 \((a-1)N/D_*\ge3N\)。又 \(\nu_{Nk}\ge-b(t)\)，逐根有
\[
  e^{-a(\nu_{Nk})_+}
       \ge e^{-\nu_{Nk}}\bigl(1-b(t)-a|\nu_{Nk}|\bigr).
\]
由 (E10) 得 \(F_n(2)\ge F_N(1)[1-D_*2^{-4N/5+o(N)}]\)。用 (E4) 除掉 \(e^{2b(x_n)}\) 后同样得到 \(K_{x_n}(2)\) 对 \(K_t(1)\) 的下界。

上界由 \(\log K_{x_{i+1}}(1)\le\log K_{x_i}(1)+16b(x_i)\) 逐层相加，误差至多 \(2^{-\kappa'N+o(N)}\)。推广到实 \(v\) 时，上界从 \(\lfloor v\rfloor\) 伸向 \(v\)，下界从 \(\lceil v\rceil\) 倒用 \(\log K_{x_{\lceil v\rceil}}(2)\le\log K_{x_v}(2)+32b(x_v)\)，后者仍由先伸空间再延热时间得到。整数范围可先改用 \(\xi/2\)。最后用 \(K_{x_v}(1)\ge K_{x_v}(2)\) 以及 \(Y=\log K(1)+\alpha\)，得到 (E8)。

## 6　未测区间上的压强

在 \(dN\le v\le N\) 将原压强补篇的 (P1) 用于相应前缀即可。实终点先取前一整层，再用 (E7)。若一致性失败，选择违反的层列，其长度至少为 \(dN-O(1)\)，仍满足原稿 (1)。对 \(v\ge (8/5-\xi)N\) 则从 \(k=\lfloor(8/5-\xi)N\rfloor\) 用 (E7) 直接给 \(-\log_2 b(x_v)\ge(24/5-3\xi)N-2v-o(N)\)。故先处理 \(N\le n\le(8/5-\xi)N\) 的整数层，最后让 \(\xi\downarrow0\) 即够。

取 \(\kappa<1\) 充分接近一，再取 \(\kappa<\kappa_1<\kappa'<1\)，使 (E4) 成立。写 \(B=2^{\kappa n}\)，固定充分小的 \(\epsilon>0\)，令
\[
       h=16^{n-N}B^{-1/2+\epsilon},
       \qquad L_0=\lfloor B^{1-\epsilon}\rfloor .
\]
由于 \(n/N\le8/5-\xi\)，有 \(4(n-N)/(\kappa n)<3/2-3\epsilon\) 一致成立，只需先令 \(\kappa\) 接近一再定 \(\epsilon\)。于是 \(h=o(L_0),\ b(x_n)=o(h)\)。

将 \(G_n\) 表中 \(h\le-\mu_{nk}\le B\) 的根按 \(O(N)\) 个 \([q,2q]\) 覆盖，\(h\le q\le B\)。沿 \(G_i(v),G_{i-1}(16v)\) 回传。用 (E3) 的证明，把中心圆弧换为[小窗 (F2)](../physical-odd110/FILTER.md) 的双弧，得到同样的估计，左右外扩各为 \(\Delta\) 倍的相对尺度。两端截点始终在 \([1/2,3]\) 内，导数下端、截尾和系数估计不变。二项截断的窗内估计用 \(L(1-z)\le 3q+r=o(J)\)。这里 (F1) 参数取 \(\widetilde B_i=2^{\kappa_1 i}\)，选 \(\sigma>0\) 满足 \(\kappa<\kappa_1(1-\sigma)\)。各层尺度 \(16^{i-n}q\) 的上端只需在 \(n\) 核对，下端只需在 \(N\) 核对，后者至少为 \(B^{-1/2+\epsilon}\ge\widetilde B_N^{-5/6}\)。

因此回传到 \(G_N\) 的全部频率满足
\[
    \tfrac12 B^{-1/2+\epsilon}\le-\mu_{Nk}
       \le 3B\,16^{N-n}\le3\cdot 2^{\kappa N}.
\]
而 (E1) 给 \(|c_0|=o(B^{-1/2+\epsilon})\)。由[原压强补篇 (P4)](../physical-odd110/PRESSURE.md) 取上端 \(2^{\kappa_1 N}\)，计入各窗倍率、加项和 \(O(N)\) 次重复，得
\[
        \#\{k:h\le-\mu_{nk}\le B\}\le B^{1-2\epsilon+o(1)}.
\]
最后对这批例外根用同篇 (P5)–(P6) 的平方消根因子，再在 \([e^{-h/L_0},e^{3b(x_n)/(4L_0)}]\) 使用同篇第 3 节的切比雪夫平方。尽管 \(h\) 可大于一，仍有 \(h/L_0=o(1)\)，故区间长度 \(\asymp h/L_0\)，系数对数 \(O(L_0\log B)=o(B)\)。例外因子在该区间至多一。若 \(b(x_n)\ge h B^{-2+3\epsilon}\)，分离指数 \(L_0\sqrt{b(x_n)/h}\gtrsim B^{\epsilon/2}\) 足以压住 \(\log G_n(1/2)\)，违反首根比较。故
\[
          b(x_n)<16^{n-N} B^{-5/2+4\epsilon} .
\]
先令段长趋于无穷，再令 \(\epsilon\downarrow0,\ \kappa\uparrow1\)，得到中段的 \(4N-3n/2\)。实端点用 (E7) 补齐，合并三段得到 (E9)。
