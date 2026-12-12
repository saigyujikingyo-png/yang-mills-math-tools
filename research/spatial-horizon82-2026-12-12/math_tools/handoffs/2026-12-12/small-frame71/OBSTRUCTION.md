# 单个 Gaussian 的窄宽度点态界在不变函数上也会失败

固定三个空间周期 \(L_i\ge4\)，群的 Lie 代数非交换。采用 [NARROW](NARROW.md) 的 \(R_*=\beta^{-1/4},\ \tau=\beta^{-1/2}\) 及 [ELECTRIC (S11)](ELECTRIC.md) 的真实酉核 \(k_\beta\)。在 \(D_{R_*}\) 上考虑任一核 \(\tilde k\)，只要求在两端输入同时共轭不变的函数时，它与 \(k_\beta\) 给出相同双线性型。则对任意固定 \(C<\infty,\ C>0\)，不存在如下点态估计
\[
  |\tilde k(y,y')-h_\tau(y'-y)|
        \le C R_*^2\,h_{\tau(1+C R_*^2)}(y'-y)
                           +{\cal E}(y,y'),\qquad
    \mathop{\rm ess\,sup}_y\int_{D_{R_*}}|{\cal E}(y,y')|\,dy'
                              =O_D(\beta^{-D})\ \text{对每个 }D>0 .
                                                                  \tag{S29}
\]
两处 \(C\) 也可取不同固定正常数。这个否证针对单一 Gaussian 和超多项式小的余核。[两侧窄核与相对算子界 (S22)–(S23)](NARROW.md) 保留原精度，不受这一反例影响。

## 1　使两条边方向的共同旋转无法消去括号

记 \(s=\tau\sqrt{\log\beta}\)。取 \(|X|=|Y|=1,\ [X,Y]\ne0\)。把
\[
 P=\frac1{\sqrt{2V}}(X,X,0),\qquad
 Q=\frac1{\sqrt{2V}}(Y,-Y,0)
\]
作为常值边表，则 \(P,Q\) 都属于 \(E\)，互相正交且模为一。下文用 \(h\) 表 \(G\) 的同时共轭正交作用。限制到开集
\[
        \|y-R_*P/2\|_2<\epsilon s,\qquad
        \|y'-y-s Q\|_2<\epsilon s
                                                                  \tag{S30}
\]
其中 \(\epsilon>0\) 是充分小的固定数。两端都在 \(D_{R_*}\) 中。给定足够大的固定 \(D_0>3\)，写
\(\delta_h=h y'-y,\ u_h=(y+h y')/2\)。对每个满足 \(\|\delta_h\|_2\le D_0 s\) 的 \(h\)，有
\[
        \left(\sum_e |[(u_h)_e,(\delta_h)_e]|^2\right)^{1/2}
                                   \ge c_L R_*s .                 \tag{S31}
\]
为证，注意逐边 \([u_h,\delta_h]=[y,h y']\)，且由 (S30) 和该距离上端可得 \(|hX-X|\le C_{D_0,L}s/R_*\to0\)。将括号表投到两方向之差
\(B\mapsto(2V)^{-1/2}\sum_x(B_{x,1}-B_{x,2})\)。
这个映射范数为 1，作用后得到
\[
          \frac{R_*s}{2\sqrt{2V}}[X,hY]+O_L(\epsilon R_*s).
\]
两份常值主项 \([X,hX]\) 精确相消。又
\(|[X,hY]|\ge|[hX,hY]|-C|hX-X|=|[X,Y]|-o(1)\)。
先固定小 \(\epsilon\) 再令 \(\beta\) 足够大，即得 (S31)。

## 2　中尾的相对增益

对小 \(A\in\mathfrak g\)，由
\(J_A=\int_0^1\exp(t\operatorname{ad}A)\,dt\) 与 \(\operatorname{ad}A\) 反对称，
\[
    \|w\|^2-\|J_A w\|^2
          =\tfrac1{12}\|[A,w]\|^2+O_G(|A|^2\|[A,w]\|^2).
\]
这可在反对称矩阵的每个二维块用
\(1-(\sin(t/2)/(t/2))^2=t^2/12+O(t^4)\) 检验。仍取 \(\|\delta_h\|_2\le D_0 s\)，则由 (S31)，
\[
    \|\delta_h\|^2-\|J_{u_h}\delta_h\|^2\ge c_L R_*^2 s^2 .
\]
重用 (S15) 的下端证明，在配对 \(\phi,-\phi\) 取 \(\cosh\ge1\) 后保留
\(\exp(-\|J_{u_h}\delta_h\|^2/(2\tau^2))\)。
(S7)、(S13) 及 (S15) 后对 \(E B\) 的四阶矩估计给
\[
 \frac{k_\beta(y,h y')}{h_\tau(\delta_h)}
  \ge
   \left(1-C_{D_0,L}
            (R_*^2+\tau^2+\tau^{-2}s^4)\right)
     \exp(c_L R_*^2\log\beta)
  \ge 1+c'_L R_*^2\log\beta .                                   \tag{S32}
\]
其中 \(\tau^{-2}s^4=\beta^{-1}\log^2\beta=o(R_*^2)\)。另一方面，
\[
          h_{\tau(1+C R_*^2)}(\delta_h)\le2h_\tau(\delta_h)
\]
对上述 \(h\) 最终统一成立。这个固定维数的比较用到 \(R_*^2\log\beta=o(1)\)。

## 3　两端作独立 Haar 平均

将任意双变量核 \(k\) 两端分别按共轭作概率 Haar 平均，记为 \(\bar k\)。若 (S29) 成立，所有相关核在这张球上可积，且
\(\bar{\tilde k}=\bar k_\beta\) 几乎处处。确实，任意有界输入在两端分别平均就成为允许的不变函数，再对矩形指示函数用双线性型相同即可。平均不增非负尾核的最大行积分。对实际的 \(k_\beta\) 和 \(h_\tau\)，同时旋转两端不改变核，所以双平均等于单独在第二端平均，即只需积分 \(h\) 一次。

在 (S30) 上，令 \(N\) 表 \(\|\delta_h\|_2\le D_0s\) 的群元集合。单位元周围半径 \(c_L s/R_*\) 的小球满足 \(\|\delta_h\|_2\le3s\)，故
\[
  \int_N h_\tau(\delta_h)\,dh
         \ge c_L\tau^{-r}\beta^{-9/2}(s/R_*)^d
         \ge c_L\tau^{-r}\beta^{-9/2-d/4}.
\]
对 \(N^c\) 上的两份自由核，积分各至多
\(C_L\tau^{-r}\beta^{-D_0^2/4}\)。选 \(D_0^2/4>7+d/4\)，用该处 \(k_\beta\ge0\) 及 \(N\) 上的 (S32)，在 (S30) 上即有
\[
 \bar k_\beta-\bar h_\tau-C R_*^2\bar h_{\tau(1+C R_*^2)}
   \ge c_L R_*^2\log\beta\;\tau^{-r}\beta^{-9/2-d/4}.
\]
若 (S29) 成立，左端至多为 \(\overline{|{\cal E}|}\)。对每个允许的 \(y\)，(S30) 中的 \(y'\) 域体积为 \(c_{L,\epsilon}s^r\)。故最大行积分至少为 \(c_L\beta^{-5-d/4}(\log\beta)^{1+r/2}\)，矛盾。这也排除了仅靠重新选取不变空间的核代表来取得 (S29) 的可能。
