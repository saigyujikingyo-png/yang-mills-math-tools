# 短圆夹逼中可以单独核对的三步

本稿只审核 [SEW](../physical-infra90/SEW.md) 和 [HOT](../physical-infra90/HOT.md)
用到的两条熵恒等式及零绕相位的自由行列式。前者是等式，后者可算出第二项。
将它们用于原 Wilson 首项还依赖同一高层历史、坏盒、局部化、绕行和有限体积消项的估计。

## 双向切片

\(K=K^*\) 为正核，\(K\psi=\psi,\ \psi>0\)，开臂核
\(P(x,y)=K(x,y)\psi(y)/\psi(x)\)，\(Z=\int K^2\) 是两臂闭迹。
给任意完整两带 \(L,B\) 的联合律，\(x=x(L),y=y(B)\) 为相向端片。正向从整带 \(L\)
出发，用 \(P\) 到 \(y\)，再以只依 \(y\) 的核延伸到 \(B\)。最便宜的末核正是原边缘条件律。
反向同理。相对熵的两项最小费用为
\[
 D^++D^- =
 I(x:y)+D(\nu_{xy}\Vert K^2/Z)-\log Z
                   +2[I(L:B)-I(x:y)].                                      \tag{D1}
\]
这里 \(K^2\) 是逐点的。正向先投到 \(x,y\)，余下付
\(I(L:y\mid x)+I(L:B\mid y)=I(L:B)-I(x:y)\)。再对反向重复，
用 \(P(x,y)P(y,x)=K(x,y)^2\) 即得。由此 \(I(L:B)\le D^++D^-+\log Z\)。
正反费用可各自按一条开链计，不能把系数 2 删掉。

半圈平移交换 \((C,L)\) 与 \((D,F)\) 时，用同一参考积测度取熵，有
\[
 I(C:D)+2[H(C,L,D)-H(C)]-H(C,L,D,F)=I(L:F\mid C,D).                         \tag{D2}
\]
上控时必须估计右端。反向用试验律给下端时只用它非负。无须假定粗臂给定粗带后独立。

## 自由色散项

设 \(\phi(x)=-\log(1-e^{-x})\)，\(p\in[-\pi,\pi]^3\)，\(r=|p|\)，
\(\omega=2\,\mathrm{arsinh}\bigl(\sqrt{\sum\sin^2(p_i/2)}\bigr)\)，其中先开方再取反双曲正弦。
以一个实李代数方向计，时间长 \(n\)，空间体积先趋无限，取 [HOT (H6)](../physical-infra90/HOT.md) 的
\(D_n=n^4(I_\infty-I_n)\)。直接得到
\[
 D_n=\frac{2}{(2\pi)^3}\int_{[-n\pi,n\pi]^3}\phi(n\omega(q/n))\,dq
  =\frac{\pi^2}{45}+\frac{8\pi^4}{945n^2}+o(n^{-2}).                         \tag{D3}
\]
时间格的乘积是 \(2(\cosh(n\omega)-\cos\theta)\)，任意绕相位都不小于零相位值。
对 \(p\ne0\)，以 \(\widehat p=2\|\sin(p/2)\|\) 记，
\[
 r/4\le\omega\le r,\qquad
 0\le r-\widehat p\le r^3/24,\qquad 0\le\widehat p-\omega\le r^3/24 .
\]
第一条用 \(\widehat p\ge2r/\pi\) 和 \(\mathrm{arsinh}\,v\ge v/2\)
在 \(0\le v\le\sqrt3\) 上成立。令 \(q=u\sigma\)，\(|\sigma|=1\)，立方内差乘 \(n^2\)
由 \(u^3/[12(e^{u/4}-1)]\) 支配。立方外尾乘 \(n^2\) 由
\(u^2\phi(u)/\pi^2\) 支配，逐点趋零。立方内逐点极限为
\[
 \frac{u^3(1+\sum_i\sigma_i^4)}{24(e^u-1)}.
\]
角平均给 \(1/15\)，径向用 \(\int u^5/(e^u-1)\,du=120\zeta(6)\) 即得。
上式同时给所有 \(n\) 的粗误差
\[
 \left|D_n-\frac{\pi^2}{45}\right|
 \le\frac{10\cdot 4^6\zeta(6)+24\zeta(5)/\pi^2}{\pi^2 n^2}.                  \tag{D4}
\]
这里的 \(8\pi^4/945\) 只属于自由格色散。热盒其余改动若只有 \(o(1)\)，
就只能读出常数项。四维原作用的相互作用次项、有限物理时距及长时压力均不能据此赋值。

[dispersion.py](dispersion.py) 独立核查 (D1)–(D3) 的有限例。数值积分用
最大坐标的三个区域，轮换后三者相等，再令 \(q=(u,ux,uy)\)。
两种阶数仅作互检，误差结论来自上面的积分证明。
