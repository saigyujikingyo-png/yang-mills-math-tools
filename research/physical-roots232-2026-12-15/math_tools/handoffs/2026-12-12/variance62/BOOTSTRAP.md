# 由原短圆递推到接近平方根的尺度

沿用 [PRESSURE](PRESSURE.md) 的格步和原转移。取 \(h=\log(2+\beta)\)。本页给出更强的时间范围。全程固定正维紧矩阵 Lie 群、忠实酉表示和原 Wilson 作用，\(V=\prod X_i\) 为最终空间格点数，\(S(n)=\log\operatorname{Tr} T^n,\ S_2(n)=2S(n)-S(2n)\)，\(T\) 已除首值。

## 1　递推常数

对二次幂 \(m\) 定义
\[
       \mathscr D_\beta(m)= S_2(m;2m,2m,2m).
\]
存在常数 \(c_*,D_*>0\)，对全部充分大的 \(\beta\) 有
\[
  \boxed{\qquad
     \mathscr D_\beta(m)\le D_* h\qquad
   \left(m=2^j,\quad 4\le m\le c_*\sqrt\beta\,h^{-7/2}\right).
  \qquad}                                                          \tag{92}
\]
证明先选定 [RECT 第 3 节](RECT.md) 的有限平坦图和 [FOURIER](FOURIER.md)、[GAUGE](GAUGE.md)、[STEIN](STEIN.md) 所需的固定小半径。令 \(m_0\ge16\) 是使各个几何和符号估计成立的一个二次幂，独立于 \(D\)。[SHAPE (91)](SHAPE.md) 的结论常数 \(C_*\) 可以在选取输入 \(D\) 之前固定。这是因为 (60) 的热熵常数进入了 (62)、(64) 的矩形阈值，而后仅用于推出固定的内部范围 (18) 和质量至少一半的事件。在 (19) 以后的实际积分里，阈值没有出现在指数或体积因子中。所有依赖输入大小的条件都可由缩小 (63) 的 \(c_D\le1\) 保证。第 61 轮的首值估计以及本轮 (47) 均不作为递推先验。

对有限多个 \(4\le m<m_0\) 先用粗力下端。将每条原边限制到单位附近半径 \(c/\sqrt\beta\) 的群球，积分给任何这批固定辅助盒
\[
 -C_{G,m_0} h\le\log Z^{\rm raw}_\beta\le0 ,
\]
因为每面作用至多 \(C/\beta\)，球 Haar 质量至少 \(c_G\beta^{-g/2}\)。由双圆公式得 \(\mathscr D_\beta(m)\le C_{G,m_0}h\)。取
\(D_*\ge\max(C_{G,m_0},3 C_*,1)\)，再固定 \(c_* =c_{D_*}\)。如果 \(m\ge m_0\) 已在 (92) 范围内，\(m/4\) 仍在同一范围。由归纳假设
\[
          S_2(m/4;m/2,m/2,m/2)=\mathscr D_\beta(m/4)\le D_* h ,
\]
恰为 [RESOLVENT (60)](RESOLVENT.md)。所以 (91) 适用于 \((m,2m,2m,2m)\) 和 \((2m,2m,2m,2m)\)。两盒的 \(N\) 相差二倍，含 \(c_G^{(1)}/\beta\) 的主项全部消去，得到 \(\mathscr D_\beta(m)\le 3 C_* h\)。据此完成归纳。同一尺度上所有不同周期的比较使用同一裸耦合。

## 2　空间延伸和原物理量

令 \(m_*\) 为不超过 \(c_*\sqrt\beta h^{-7/2}\) 的最大二次幂，故
\[
                m_*\asymp_G\sqrt\beta\,h^{-7/2},\qquad
           \zeta_*=\beta^{-3/2}h^{23/2}\asymp_G h/m_*^3 .          \tag{93}
\]
对全部 \(X_i\ge2m_*\)，以 (92) 和 [PRESSURE (49)](PRESSURE.md) 逐轴延伸，得到
\[
 \boxed{\qquad 0\le S(n)\le S_2(n)\le C_G V\zeta_*
                         \qquad(n\ge m_*).\qquad}                 \tag{94}
\]
对 \(4\le n<m_*\) 改取不超过 \(n\) 的最大二次幂使用 (92)，则在同一空间上有
\[
          S_2(n)/V\le C_G\min\big(\beta^{-3/4}h+n^{-3},
                                     h n^{-3}+\zeta_*\big)          \tag{95}
\]
并可扩至所有 \(n\ge3\)。第一项来自[第 61 轮 (71)](../variance61/HARDY.md)，仅用于范围对照。只要满足各自的尺寸要求，亦可选其他已证上端。\(S_2\) 对时间实幂的单调性从原谱给出，不需非整数圆的路径表示。偶数条件仅用于辅助格，目标空间的三条周期任意整数均可。

沿[主稿 (14)–(27)](../relative-pressure61/PRESSURE.md) 的原物理几何，\(R\ge2\) 为物理长度，\(a_{\rm lat}\) 为格距，\(L=R/a_{\rm lat},\ V=L^3\)，\(n=t/a_{\rm lat}\)。对 \(m_*\le n\le L/2\) 和 \(L\ge2m_*\) 同格得到
\[
     0\le \mathcal B_R(t)
       \le S_2(n)-(1-1/R)S_2(L)
       \le C_G V\beta^{-3/2}[\log(2+\beta)]^{23/2}.                 \tag{96}
\]
此式直接用两个普通圆的上端，斜环没有单独要求。若所有时间取整数步且 \(2m_*\le n\le L/2\)，把 (52) 的 \(m,\zeta\) 同时换成 \(m_*,\zeta_*\)，即可用同一有限荷压缩矩阵求四圆，绝对计算误差 \(O_G(\beta^{-1})\)，对数秩至多 \(C_G V\zeta_*\)。对数秩也可从
\[
  \log\operatorname{rank}\mathbf1_{[0,E]}(-\log T)
    \le \inf_{u\ge3}\{uE+S(u)\}
    \le C_G\big[(V h)^{1/4}E^{3/4}+V\zeta_*\big]\quad(0<E\le V)
\]
看出相同余项。末步用 (95) 的第二项和 \(u=\max(3,(V h/E)^{1/4})\)。

## 3　使用边界

令 \(n=\lfloor\beta^\alpha\rfloor\)，任一固定 \(0<\alpha<1/2\) 在充分大 \(\beta\) 后落在 \(m_*\) 以下。(95) 给 \(S_2(n)/V=O_G(h/n^3)\)。这个等尺度盒递推将带对数损失的上端扩大到接近平方根的尺度。另用 [THIN 第 4 节](THIN.md) 的短轴比较，才得到固定幂步数的 Stefan–Boltzmann 常数。

沿十月原提取，固定 \(R\) 先细化时 \(\beta\asymp\log(1/a_{\rm lat})\)。即使在物理 \(t=C\log R\) 的可用盒中，(96) 除以 \(R^3\) 后右端仍按
\[
    a_{\rm lat}^{-3}
      [\log(1/a_{\rm lat})]^{-3/2}
      [\log\log(1/a_{\rm lat})]^{23/2}
\]
发散。用较长物理圆的真实有向相消仍是缺口。本轮递推在 (63) 依赖 \(m\ell^2\eta\) 小，且 (90) 只把高模压力比较到了首个 \(1/\beta\) 修正。在同一固定 \(\beta\) 下不能把 (92) 无条件递推到任意格步。这组上端尚不能通过 (24)–(26) 推出正物理质量隙。

