# 对径层、首个动量与 Nyquist 模的最优系数

对[同一普通周期盒的空间转移](README.md)，令 \(H=L/2,\ S_j\) 为任意实、普通 \(z\) 键中点镜偶的单键层词的等插入 Fourier 方差，\(A=LC_H\) 为等插入对径量。写

\[
  \ell_L=\sec^2(\pi/L),\qquad
  \kappa_L=\tfrac23(H^2-1)\tan^2(\pi/L).
\]

对所有偶 \(L\ge4\)，有

\[
 \boxed{\quad S_H+A+\ell_L(S_1-S_H)
       \le S_0\le S_H+A+\kappa_L(S_1-S_H).\quad}                 \tag{5}
\]

这里 \(1\le\ell_L\le\kappa_L\le2\)。固定对径项系数为一时，两端系数就这一空间转移谱类均为最优。\(L=4\) 两系数都等于二，(5) 成为逆 Fourier 恒等式。

## 单个空间转移谱分量

沿用实对称插入核 \(K\)。\(r=1,\ldots,L-1\) 的相关是等能常数与 \(k_s(r)=s^r+s^{2H-r}\) 的非负叠加。写 \(D=S_0-S_H,\ X=S_1-S_H\)。真实同层接触同时在 \(D,X\) 中消去，对径量只读 \(r=H\)。等能常数给 \(A=D,\ X=0\)。对非等能单项，令 \(\zeta=-\log s>0,\ u=\cosh\zeta-1,\ a_j=1-\cos(\pi j/H)\)，直接用两个 Fourier 差得

\[
 \frac{A}{D}=\frac{H\sinh\zeta}{\sinh(H\zeta)}
      =\prod_{j=1}^{H-1}(1+u/a_j)^{-1},\qquad
 \frac{X}{D}=\cos^2(\pi/L)\frac{u}{u+a_1}.
\]

第一个等式使用 \(U_{H-1}(\cosh\zeta)=\sinh(H\zeta)/\sinh\zeta\)。其全部根为 \(\cos(\pi j/H)\)，在 \(u=0\) 归一为 \(H\)。将双曲正弦商在 \(\zeta=0\) 展开到二阶，或对乘积在 \(u=0\) 求对数导数，可得 \(\sum_{j=1}^{H-1} a_j^{-1}=(H^2-1)/3\)。[NIST DLMF，第二类 Chebyshev 多项式](https://dlmf.nist.gov/18.5.E2)

下端只用 \(A/D\le a_1/(a_1+u)\)。上端先完整保留首因子，再估余项

\[
 1-\frac{A}{D}
 =\frac{u}{u+a_1}
   +\frac{a_1}{u+a_1}\left[1-\prod_{j=2}^{H-1}(1+u/a_j)^{-1}\right]
 \le \frac{u}{u+a_1}\,a_1\sum_{j=1}^{H-1}a_j^{-1}.
\]

此处余项至多 \(\sum_{j\ge2}u/a_j\)。乘回 \(D\) 并逐壳相加即得 (5)。单壳上 \((D-A)/X\) 分别在 \(u\to\infty\)、\(u\downarrow0\) 时趋于 \(\ell_L,\kappa_L\)。二态周期 Ising 链取 \(\tanh J=s\) 及键词 \((\sigma_z+\sigma_{z+1})/2\)，正距离相关就是这一个壳的正倍数，故两端极限也由有限的正转移实例逼近。

\(\kappa_L/\ell_L=a_1\sum_j1/a_j\ge1\)。\(H\ge3\) 时，由 \(\tan x/x\) 递增得 \(H\tan(\pi/(2H))\le3\tan(\pi/6)=\sqrt3\)，故 \(\kappa_L\le2\)。两系数的差还有统一上确界

\[
 0\le\kappa_L-\ell_L\le\pi^2/6-1 .
\]

令 \(x=\pi/(2H)\)，则 \(\kappa_L-\ell_L=(2H^2-5)\tan^2x/3-1\)。用 \(\tan^2x\le x^2/(1-x^2)\)、\(2H^2x^2=\pi^2/2<5\) 得上端，送 \(H\to\infty\) 达到极限。

## 两格时距的实际端点费用

令 \(D_n=W_n(0)-W_n(H),\ X_n=W_n(1)-W_n(H)\)，并记
\[
 D^-=D_0-D_2,\quad X^-=X_0-X_2=\Delta_1-\Delta_H,\quad A^-=Y_0-Y_2 .
\]
对 \(F^-=(G_z(0)-G_z(2))/\sqrt2\) 使用 (5)，得到两个可直接用同盒数据支付的非负数
\[
 e_{\rm lo}=\tfrac12(D^--A^--\ell_L X^-),\qquad
 e_{\rm hi}=\tfrac12(A^-+\kappa_L X^--D^-).
\]
它们的和仅为 \((\kappa_L-\ell_L)X^-/2\)。对 \(F^+=(G_z(0)+G_z(2))/\sqrt2\) 再用 (5)，消去同一 \(F^-\) 的读数，得到

\[
 \boxed{\quad Y_2+\ell_L X_2-e_{\rm lo}
          \le D_2\le Y_2+\kappa_L X_2+e_{\rm hi}.\quad}           \tag{6}
\]

因为 \(0\le X^-=\Delta_1-\Delta_H\le J/\beta^2\)，分别以单一预算代替端点时最多支付 \((\kappa_L-\ell_L)J/(2\beta^2)\)，各 \(L\) 一致小于 \(J/(3\beta^2)\)，其中 \(J=379/2\)。这也推出较宽的 \(\kappa_LJ/(2\beta^2)\) 上端费用。两端总预算使用 \(\Delta_1-\Delta_H\) 的实际值时保持随 \(L\) 的系数差。\(X_2\) 符号自由，(6) 的区间长度始终等于 \((\kappa_L-\ell_L)(X_2+X^-/2)\)，因括号是 \(F^+\) 的两个空间模式方差差的一半。\(L=4\) 时 \(e_{\rm hi}=e_{\rm lo}=0\)。系数最优性的见证针对 (5)，两格 Wilson 真空在 (6) 中所占的具体位置由原作用决定。

式 (6) 给原问题的上端 \(W_2(0)\le Y_2+\kappa_L W_2(1)-(\kappa_L-1)W_2(H)+e_{\rm hi}\)。负的 Nyquist 项可保留。普通空间环、同一裸词和两格的时间量词见[主稿式 (1)](README.md)。

从项目根运行以下只读标准库检查。将 \(a_1\) 夹在 \(U_{H-1}(1-a)\) 的首个正根区间，逐项有理复核 799 个谱分量。另构造四个时间片、四或六个空间列的各向同性周期 ferromagnetic Ising 环面，每个相同相邻自旋贡献权四。以全 16 态切片整数转移计算同一中心化键词 \(\sigma_z+\sigma_{z+1}+\sigma_z\sigma_{z+1}\) 的等时及两格配对，在 \(r=0\) 把两个插入都乘入同一核，检查 \(e_{\rm lo},e_{\rm hi}\) 的符号、和及 (6)。四格费用严格为零，六格两项都严格为正。这一复算检验时间极化中容易移错的符号。[只读检查](sharp.py)

~~~sh
python3 -B math_tools/handoffs/2026-12-04/momenta43/sharp.py
~~~
