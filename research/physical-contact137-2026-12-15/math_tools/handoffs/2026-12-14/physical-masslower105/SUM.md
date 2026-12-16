# 两个原作用积分与一条四次上界

按 [CURVATURE (77)–(82)](CURVATURE.md) 取 \(X,Q,\delta,\eta_j\)。本页的作用项都消去同一空间的真空导数。定义两个实尺度上的累计量
\[
        A(x)=\int_{-\infty}^x X^{-1/4}\delta\eta_0\,ds,\qquad
        B(x)=\int_{-\infty}^x X^{-1}\delta\eta_1\,ds .               \tag{83}
\]
这里 \(s=\log(u/u_0)\)。积分下限使用 [第 91 轮 (T1)](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md) 给的 \(X\to\infty\)。每段先在固定有限上下限按原限序取出，再将下限送到热端。若只有有限区间的表，可从任意起点另加下面 (84) 的起始值。

## 1　上界及精确余项

按 (79) 有
\[
     R:=\tfrac32 A=QX^{-1/4},\qquad
     P:=6B=(4Q-3)/X,\qquad
     D_*=R^4-P=\frac{(1-Q)^2(Q^2+2Q+3)}X .
                                                                    \tag{84}
\]
所以对每个有限 \(x\) 有严格界
\[
       0<R<1,\qquad 4R-3<P<R^4,\qquad
                      B<\frac{27}{32}A^4 .                        \tag{85}
\]
确实 \(Q<1,\ X>1\) 由短时热迹无界，且
\[
        P/R^4=(4Q-3)/Q^4,\qquad
        \frac{d}{dq}\frac{4q-3}{q^4}
                          =\frac{12(1-q)}{q^5}>0\quad (0<q<1).
\]
因 \(Q>R\)，下界也成立。两个积分足以唯一恢复 \(Q,X\)。
另有
\[
      D_*\ge6R^4\delta^2,\qquad
      \delta\le\frac{\sqrt{D_*}}{\sqrt6\,R^2},\qquad
      U=X\delta\le\frac{\sqrt{D_*}}{\sqrt6\,R^6}.                   \tag{86}
\]
第一式只需 \(Q^2+2Q+3\ge6Q^4\)。所以 [TRIANGLE (65)](TRIANGLE.md) 的三种上端均可换成相应的累计作用余项。只要注意在每个 \(x\) 先算两个有符号积分，再取正平方根。

## 2　一个固定尺度上的原相下端

采用 [CUBE (1)、(6)](CUBE.md)、[LINEAR (1)](../../2026-12-13/physical-seed89/LINEAR.md) 和 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 的前提。在任一固定 \(u=u_0e^x\) 有
\[
 \boxed{\qquad
      D_*\le2^{-316} R^{60}\quad\Longrightarrow\quad
      \delta\le2^{-159}X^{-7}\quad\Longrightarrow\quad
      \Delta_\xi\ge \frac3{2^{19}u}\quad\text{对全部指定支撑相}.
 \qquad}                                                           \tag{87}
\]
第一步用 (86)，即
\(\delta\le(2/\sqrt6)\,2^{-159}R^{28}\le2^{-159}X^{-7}\)。
第二步只需三个普通时长，不用热端导数或 (83)。确实 \(U\le2^{-159}X^{-6}\)，
[TRIANGLE (67)](TRIANGLE.md) 给
\[
       g\le4(1+2\sqrt U)U\le\tfrac92 U,\qquad
       b\le644\sqrt g ,
\]
因 \(\sqrt g<1/32\)。令 \(M=(7/5)2^{22}X\)，有
\[
       M^3 b<1/3<\log(7/5),
\]
第一步平方后只需 \(9(7/5)^6 644^2(9/2)<2^{27}\)，第二步用
\(\log z>2(z-1)/(z+1)\) 对 \(z>1\) 成立。于是
\(K(u;(Mu)^3)\le X\exp(M^3b)<(7/5)X\)。
一次 LINEAR 即得所述原相下端。这里并未把局部真空首根与任何指定相认同。

## 3　靠近上界时的整数

若沿一列 \(x_j\to\infty\) 有
\[
          \liminf_j A(x_j)>0,\qquad
          \frac{27}{32}A(x_j)^4-B(x_j)\longrightarrow0,            \tag{88}
\]
则必有一个有限 \(j\) 通过 (87)。另外，该列上 \(X\) 有界、\(Q\to1\)，故 \(g\to0\)。由 [整数识别 (36)](DISSIPATION.md)，任一收敛子列 \(X\to m\) 的极限是正整数。此时两项作用的积分满足
\[
              A\to\tfrac23 m^{-1/4},\qquad B\to1/(6m).             \tag{89}
\]
若 (88) 沿全部实尺度成立，连续性迫使 \(m\) 相同。再采用 [ENDPOINT (37)](ENDPOINT.md) 的整数定理前提，得所有定比实形状及有理缝上对同一整数的指数收敛。反过来若已有那种收敛，三个普通配分都趋于该整数，立即推出 (89)。本页未声称仅有真空相内的质量隙就推出 (89)。

### 有符号响应的必要转向

若 (88) 成立，则在小盒端 \(\eta_1\) 的负号以后，至少有一处 \(\eta_1>0\)，也至少有一处 \(\eta_1>Q^3\eta_0\)。第一条用 (79)、(82) 以及 \(P\) 后来为正，第二条用
\[
              D_*'=6X^{-1}\delta(Q^3\eta_0-\eta_1)
\]
和 \(D_*>0\) 在 (88) 下趋零。两处未必相同。若删掉 (88) 的第一项，下限为零时热端本身就使 \(D_*\) 趋零，不能仅据此使用 (87)。本页没有证实冷端的积分接近上界。
