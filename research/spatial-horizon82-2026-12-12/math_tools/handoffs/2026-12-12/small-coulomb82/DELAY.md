# 一个局部改动及其整圈损失

用 [PRICE (D1)–(D2)](../small-coulomb81/PRICE.md) 的单轴量。记 \(A=\pi^2\)，\(X(t)=t(2\pi-t)\)，\(\Phi(t)=G(X(t))\)。由 [CONVEX (C8)](../small-coulomb78/CONVEX.md)，\(G\) 严格递增且凸，\(G(0)=0\)。记
\[
   \Delta_\lambda=F_\lambda(2\pi)-J_0+\lambda T_0,\qquad
                         0\le\lambda\le P_0=G(A).
\]
[FIELD (D30)](../small-coulomb81/FIELD.md) 给 \(\Delta_\lambda\ge\lambda^2/P(L)\)，且 \(\Delta_\lambda\) 非减，由截能时间不超过 \(T_0\) 即得。

对整数 \(k\ge1\) 定义 \(D_\lambda(0)=0\)，
\[
 \begin{split}
 D_\lambda'(t)&=
 \sqrt{2\left(\Phi(t)-\lambda
         -\frac{(\lambda-2\Phi(t/2))_+}{k}\right)_+}
                      &&(0\le t\le\pi),\\
 D_\lambda'(t)&=F_\lambda'(t) &&(\pi\le t\le2\pi).
 \end{split}                                                       \tag{E1}
\]
在 \(\pi\) 两式相同。事实上 \(\Phi(\pi/2)\ge P_0/2\)。
本页证明
\[
 \boxed{\qquad
  0\le F_\lambda(t)-D_\lambda(t)
     \le\frac{9\sqrt6}{16\sqrt k}\,\Delta_\lambda,
                       \qquad 0\le t\le2\pi .
 \qquad}                                                           \tag{E2}
\]
右侧系数在 \(k=1\) 时严格小于 \(3/2\)，在 \(k\ge2\) 时严格小于一。这里只改动首半圈，在次半圈中差值恒定。

## 1　穿过截点的直线

端点 \(\lambda=0,P_0\) 的损失为零。否则令 \(a=G^{-1}(\lambda)\)，
\(R=A/a>1,\ g(v)=G(av)/\lambda\)，以及
\[
 H(z)=\sqrt{(z-1)_+}-\sqrt z+\frac1{2\sqrt z},\qquad z>0 .
\]
对 \(t\) 的前、后半圈一起换元 \(X(t)=av\)，得
\[
    \frac{\Delta_\lambda}{\sqrt{2\lambda a}}
       =\int_0^R\frac{H(g(v))-H(v)}{\sqrt{R-v}}\,dv.                \tag{E3}
\]
确实 \(\int_0^R H(v)(R-v)^{-1/2}dv\) 的三项依次为
\(\pi(R-1)/2,-\pi R/2,\pi/2\)。因 \(g(1)=1\) 且凸，\(g(v)\le v\) 在一以下成立，在一以上有 \(g(v)\ge v\)。函数 \(H\) 在一以下递减、以上递增，后一条由
\((1-1/z)^{-1/2}\ge1+1/(2z)\) 得出。所以 (E3) 的差逐点非负。

设
\[
      e=\min\{1/2,1-2g(1/2)\},\qquad b=\sqrt{(1-e)/2}.
\]
在 \([0,1]\) 上，\(g\) 不超过依次连接
\((0,0),(1/2,b^2),(1,1)\) 的折线 \(g_*\)。由
\(\int_0^x H(z)dz=\sqrt x-2x^{3/2}/3\) 在 \(0\le x\le1\) 成立，得到
\[
 \begin{split}
    \frac{\sqrt R\,\Delta_\lambda}{\sqrt{2\lambda a}}
      &\ge\int_0^1[H(g_*(v))-H(v)]\,dv\\
      &=\frac{e}{1+e}\left(\frac1b-\frac{2b}3-\frac13\right)
       =\frac{e}{3(1-e)}\frac{b(3+2b)}{1+b}
       \ \ge\ \frac49\frac{e}{1-e}.
 \end{split}                                                       \tag{E4}
\]
最后用 \(b\ge1/2\)。折线的两段斜率为 \(1-e,1+e\)。

## 2　首半圈中的损失

损失只在 \(t\le\pi\) 且 \(\Phi(t)>\lambda>2\Phi(t/2)\) 时发生。仍写 \(X(t)=av\)，于是 \(v>1\)。有
\[
              2\Phi(t/2)\ge\lambda(1-e)v .                        \tag{E5}
\]
一方面 \(X(t/2)\ge X(t)/2\)，凸性给
\(2\Phi(t/2)\ge 2\lambda g(v/2)\ge2\lambda v g(1/2)\)。
另一方面 \(\sqrt{\Phi(t)}\le2\sqrt{\Phi(t/2)}\)，可用 [SHAPE (P3)](../small-coulomb76/SHAPE.md) 的非负余弦系数逐项比较
\(1-\cos(nt)\le4(1-\cos(nt/2))\)。因此
\(2\Phi(t/2)\ge\Phi(t)/2\ge \lambda v/2\)。两者合用即 (E5)。

由 \(\sqrt x-\sqrt{(x-y)_+}\le\sqrt y\) 和首半圈的换元，令 \(N=1/(1-e)\)，有
\[
 \frac{F_\lambda(\pi)-D_\lambda(\pi)}{\sqrt{2\lambda a}}
   \le\frac1{2\sqrt k}\int_1^{\min(R,N)}
       \frac{\sqrt{1-(1-e)v}}{\sqrt{R-v}}\,dv .
\]
若 \(e=0\) 则已完成。将右侧积分乘 \(\sqrt R\)。当 \(R\ge N\) 时可将 \(R\) 降至 \(N\)，因 \(R/(R-v)\) 递减。现取 \(1<R\le N\)，令 \(s=(R-1)/(N-1)\in(0,1]\)。以 \(v=1+(R-1)u\) 换元，得
\[
 \begin{split}
 \sqrt R\int_1^R\frac{\sqrt{1-(1-e)v}}{\sqrt{R-v}}\,dv
   &\le\frac e{1-e}\sqrt s
                        \int_0^1\frac{\sqrt{1-su}}{\sqrt{1-u}}\,du\\
   &\le\frac e{1-e}\,2\sqrt{s(1-2s/3)}
    \le\sqrt{\frac32}\,\frac e{1-e}.
 \end{split}
\]
中间用概率测度 \(du/(2\sqrt{1-u})\) 下的均值 \(2/3\) 和平方根凹性。与 (E4) 相除即得 (E2)。
