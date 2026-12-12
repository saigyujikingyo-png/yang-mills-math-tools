# 四次列矩的符号

在单位叉积的原坐标 \(Y\) 上，取 [VIRIAL (V4)](VIRIAL.md) 的同一真张量态的等范数方向，写
\[
 U_4(Y)=\sum_{i=1}^3 |y_i|^4,\qquad
 \Delta U=\langle u_E,U_4 u_E\rangle
                -\langle u_T,U_4u_T\rangle .
\]
结论为
\[
                   \boxed{5.621068<\Delta U<5.621120 .}              \tag{F1}
\]
该数尚未乘作用中的四阶系数。若回到基本 \(SU(2)\) 的 \(x_i=2^{-1/3}y_i\)，四次齐次量相应乘 \(2^{-4/3}\)。

## 1　同一多项式的两种精算

沿用 [ALGEBRA](ALGEBRA.md) 的 \(\zeta=7/2,\ Z=\sqrt\zeta\,Y\)，及其中在 \(Z\) 坐标定义的 \(A,U,V,a\)。按 (A5) 计算角向核，只需把 \(B\) 换成 \(a F\)，因为一列的平方长度为 \(a/\zeta\)。于是两个试探读数分别为
\[
 p_E=\frac{45}{2N\zeta^2}\mathbb E (aF)_E^2,\qquad
 p_T=\frac{45}{3N\zeta^2}\mathbb E (aF)_T^2 .                         \tag{F2}
\]
下标表示 (A4) 后的二次型。与伸缩导数的比，四次矩没有 (A3) 的系数 2，明确保留 \(\zeta^{-2}\)。

也可用 (A7) 的 \(H_u\) 直接作用。若记旋转压缩后的差算子为 \(O\)，则在等变多项式上
\[
 O F=-2\zeta^{-2}\mathbb E_u H_u(a^2 F).                              \tag{F3}
\]
系数 \(-2\) 来自这里取 \(E-T\)，(V5) 取 \((T-E)/2\)。[quartic.py](quartic.py) 核对 (F2) 的差和 (F3) 在整份主波上的均值为完全相同的分数，所得
\[
 \begin{split}
 25.13884909&<p_E<25.13884910,\qquad
 19.51775489<p_T<19.51775490,\\
 5.621094193&<p=p_E-p_T<5.621094194,\qquad \|(O-p)w\|<5.87 .
 \end{split}                                                        \tag{F4}
\]

## 2　投影损失与辅助波

取 [VIRIAL (V6)](VIRIAL.md) 的 \(v=(1-P)w\)，\(a_0=0.000163\) 为其范数上界，\(X=0.00074,\ J=mX+\omega+5\delta\)。对 \(r^{3/2}v\) 应用 \(h\succeq3r/2\)，得到
\[
 \tfrac32\|r^2 v\|^2
 \le \operatorname{Re}\langle r^2v,r h v\rangle
           +\tfrac98\int r |v|^2
 \le J\|r^2v\|+\tfrac98 a_0 X .
\]
取正根上端可用 \(Y_*=0.00325\)。每个方向有 \(0\le U_4\le r^4\)，所以 \(|\langle v,O v\rangle|\le Y_*^2\)。用 (V8)，直接以 \(5.87 a_0\) 控制线性配对，已得
\[
                         5.619<\Delta U<5.624 .                       \tag{F5}
\]

为了收窄区间，[quartic.txt](quartic.txt) 存放的是 \(49T\) 的整数系数，与 (F3) 计算时的额外分母 49 相配。对原式中的 \(T\) 得到
\[
 \|(O-p)w-(h-m)T\|<0.045,\qquad
 \|T\|<3.17,\qquad |\langle(h-m)w,T\rangle|<10^{-15}.
\]
因而
\[
 |\Delta U-p|\le
 \frac{2(0.045 a_0+3.17\delta+10^{-15})+Y_*^2+|p|a_0^2}{1-a_0^2}
 <0.000025446.
\]
这给出 (F1)。加权误差直接用于未重新归一的 \(v\)，归一费用在分母中单独计入。
