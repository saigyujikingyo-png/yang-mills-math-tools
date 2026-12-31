# 在原峰保留多项式概率的多窗

沿 [首页](Multiply.md) 同一只 \(T\) 和全部量词。以下把 [峰窗独核 (3)](Audit.md) 的一只宽一窗改为
\[
       \boxed{\quad c_m\frac{\sqrt L}{(\log L)^2}\quad}
\]
只互不交宽一窗，逐窗仍有
\[
 \sup J\le -DL-c_m\sqrt L,\qquad
 p(J)\ge c_m L^{-3/2},\qquad
 \#J\ge X^{1+D}e^{c_m\sqrt L}.
 \tag{N1}
\]
这里 \(D=-2E_p\mu/L\) 来自原 \(T\)，没有把它换成 \(B\)。对角选晚有 \(L^{1/2-o(1)}\) 窗，各至少 \(X^{4/3}\exp(L^{1/2-o(1)})\) 份根，原概率至少 \(L^{-3/2-o(1)}\)。本页不声称这些窗承担正比例热权。

## 一　起点在均值的负侧

由 [Windows §三](Windows.md) 在最后一次分格前的下端，某固定 \(\epsilon_m>0\) 给出
\[
   p\{-K mL\le\mu\le-DL-\epsilon_m\sqrt L\}
            \ge\epsilon_m/\sqrt L.                              \tag{N2}
\]
该式只需 Windows (5)、(6)、(9)。事实上 \(p\{1/16\le V\le Km\}\ge c_m\)，去掉 \(|V-D|\le b_m/\sqrt L\) 后仍留固定正量。于是 \(E|V-D|g(V)\ge c_m/\sqrt L\)，(5) 给正部同阶下端，削去极尾及靠近 \(D\) 的窄段即得 (N2)。

以下沿任一反例列，取 [负窗稿 L2、L3、L9](Negative.md) 的子列。该列中的各正常数可依子列。若原结论没有统一 \(c_m>0\)，便能选使 \(c_m=1/n\) 失败且 \(L\to\infty\) 的反例列，故子列证明足够。设 \([-D_0T,-\delta T]\) 为覆盖 (N2) 并在两端各留正比例余量的负紧带，\(0<\delta<D_0\)。下文 \(w\) 在此带中。换轴概率的特征函数为
\[
              \Phi(b)=Z(T,1+ib)/Z(T,1).
\]
有 \(Z(T,1)\asymp_m e^{Ta}\asymp_m h_n\)。所以在原峰无需 L5 的消零因子，L2 的平台项可以原样保留。

## 二　抛物线上控制高阶导数

固定充分小的 \(\rho>0\) 和 \(\gamma>0\)。由 L9 的抛物线估计及其端点矩形的调和上界，
\[
\begin{array}{ll}
 |e^{-ibw}\Phi(b)|\le C e^{-cT v^2},&
     b=v+i\gamma v^2,\quad |v|\le2\rho,\\
 |e^{-ibw}\Phi(b)|\le C e^{-cT y},&
     b=\pm2\rho+iy,\quad 0\le y\le4\gamma\rho^2 .
\end{array}                                                     \tag{N3}
\]
确实表中三部分是平台、首簇、L2 指数小余项。平台及余项乘 \(e^{w\Im b}\) 立即有此界。首簇的额外实部至多为弧上 \(\gamma\delta v^2/8\)、竖段上 \(\delta y/2\)，由 \(w\le-\delta T\) 吸收。这里没有频移。

取 \(k=\lceil\log T\rceil\)，令
\[
 b_k(v)=a_k(1-v^2/\rho^2)^k\mathbf1_{|v|\le\rho},\qquad
 \int b_k=1,\qquad
 K_k(z)=\left(\int e^{ivz} b_k(v)\,dv\right)^2 .
\]
对于实 \(z\)，有
\[
\begin{aligned}
 &0\le K_k(z)\le1,\quad K_k(z)\ge 1/2\quad (|z|\le d\sqrt k),\\
 & K_k(z)\le \min\{1,Ck/z^2,(Ck/|z|)^{2k}\}.
\end{aligned}                                                    \tag{N4}
\]
第一行用对称性和 \(\int v^2 b_k(v)\,dv=\rho^2/(2k+3)\)，\(d>0\) 固定。第二行用 \(a_k\le C\sqrt k\)，一次分部积分的总变差为 \(2a_k\)，再用 \(k\) 次分部积分。端点零点为 \(k\) 阶，展开二项式得 \(\|b_k^{(k)}\|_1\le(Ck)^k\)。

定义 \(f(w)=\int K_k(\mu-w)\,dp\)。\(K_k\) 的 Fourier 权 \(B_k=b_k*b_k\) 只在 \([-2\rho,2\rho]\) 非零，正负各半段分别是多项式。正段的延拓由
\[
  B_k^+(z)=a_k^2\int_{z-\rho}^{\rho}
      (1-u^2/\rho^2)^k(1-(z-u)^2/\rho^2)^k\,du
\]
给出。代入 \(u=z-\rho+(2\rho-z)v,\ 0\le v\le1\)，在固定小复域有 \(|B_k^+(z)|\le C^k|2\rho-z|^{2k+1}\)。负段用 \(B_k^+(-z)\)。因而对
\(\int (-ib)^k B_k(b)e^{-ibw}\Phi(b)\,db=f^{(k)}(w)\)
分半段移路，零点处抛物线与实轴相接，不跨越多项式折点。由 (N3)
\[
\begin{aligned}
 |f^{(k)}(w)|
 &\le C^k\int_{\mathbb R}|v|^k e^{-cT v^2}dv
       + C^k\int_0^\infty y^{2k+1}e^{-cT y}\,dy\\
 &\le T^{-1/2}(Ck/T)^{k/2}.
\end{aligned}                                                    \tag{N5}
\]
最后一步可将 \(|v|^k e^{-cT v^2/2}\) 取极大值。竖段是 \(C^k(2k+1)!/(cT)^{2k+2}\)，\(k=\lceil\log T\rceil\) 时可吸收。若用固定三角权，竖段误差不能直接这样高阶化。

## 三　从一段热权到多只单位格

把 (N2) 按长度 \(d\sqrt k\) 分格，取质量最大的一格中点 \(w_0\)（最末不足一格按实长计）。由 (N4)，
\[
                   f(w_0)\ge c\sqrt k\,L^{-3/2}.
\]
令 \(I=[w_0-h,w_0]\)，\(h=c_0\sqrt{Tk}\)，仍在上述负紧带内。用 (N5) 在 \(w_0\) 展开至 \(k-1\) 次，得多项式 \(P\) 满足
\[
          \|f-P\|_I\le T^{-1/2}(C c_0)^k\le T^{-4},
\]
其中 \(k!\ge(k/e)^k\)，\(c_0>0\) 固定充分小。令 \(F=\max_I f\)。则在某个长至少 \(c h/k^2\) 的子段上有 \(f\ge F/2\)。为核对常数阶，把 \(I\) 化成 \([-1,1]\)，所得多项式记作 \(P_0\)。\(z^kP_0((z+z^{-1})/2)\) 为次数至多 \(2k\) 的多项式，模至多 \(\|P\|_I\max(1,|z|^{2k})\)，用圆盘内外的最大值原理。对单位圆上的点取半径 \(1/k\) 用 Cauchy，得 \(P_0(\cos\theta)\) 的导数至多 \(CkF\)。在对应 \(f\) 最大点一侧取长 \(c/k\) 的角区间，映回 \(I\) 至少长 \(ch/k^2\)。

在这段中再去掉距 \(I\) 两端小于 \(C_1 k\) 的点，仍留同阶长度。对每个所余的 \(w\)，\(|\mu-w|>C_1 k/2\) 对 \(f(w)\) 的贡献由 (N4) 至多 \(T^{-4}\)，取 \(C_1\) 充分大即可。余下每段长 \(d\sqrt k\) 的小格都可取 \(I\) 中的中心，所以格质量至多 \(2F\)。按到 \(w\) 的距离将它们排列，(N4) 的 \(Ck/z^2\) 界给
\[
 \int_{C_2\sqrt k<|\mu-w|\le C_1k/2} K_k(\mu-w)\,dp
       \le C F/C_2 .
\]
取固定 \(C_2\) 足够大，便得 \(p\{|\mu-w|\le C_2\sqrt k\}\ge F/4\)。分成单位格，至少一格质量 \(\ge c F/\sqrt k\ge c L^{-3/2}\)。中心间距取 \(3C_2\sqrt k+4\)，故不同中心给互不交的整格，数目至少
\[
        c\, h/(k^2\sqrt k)=c\sqrt T/k^2.
\]
这些整格的右端都至多 \(w_0+C_2\sqrt k+1\le-DL-\epsilon_m\sqrt L/2\)。由 \(Z(T,1)\asymp X\) 和每份根的权重上端得 (N1)。格原点可避开谱点，实际转回只用先定的有限批窗口。
