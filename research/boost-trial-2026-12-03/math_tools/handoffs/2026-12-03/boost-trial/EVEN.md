# 同一八阶源的居中份额再校准

本页把 [PROJECT (3)](../boost-prefix/PROJECT.md) 的时间反射平均与工具侧 [上轮快度偶性](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5c90fe2f49e4587acd46cb6da7f88c318ff7b577/research/window-cut-2026-12-03/math_tools/handoffs/2026-12-03/window-cut/EVEN.md) 合用。没有相位，x 切口穿过源中心。固定单一 $T_{33}$ 或固定去迹 33 的同阶八次 z 导数，任一固定有限时间表。按原分离矩接口先逐表取物理极限。

记旧半侧预测平方份额为 q。对每个同表方向，时间反射平均后正号偶波满足
\[
 q\le\tfrac12+\tfrac12 E\operatorname{sech}(\pi\omega).
\]
这是抽象投影上端。设 $x=\pi|\omega|$，$I=\int_{-1}^1(1-v^2)^8dv=65536/109395$，$J=\int_{\mathbb R}\operatorname{sech}^9u\,du=35\pi/128$，$L=\pi^2 I/J^2$。球面方位权为 $(1-v^2)^{8+j}$ 的非负组合，$v=p_x/|\mathbf p|$。由 $\cosh u\le(1-v^2)^{-1/2}$ 以及更高 j 的中心集中，有 $E\cosh^9u\le J/I$。快度波逐横向标签为偶，故 Fourier 指数可换成余弦。先用 $\cosh^9 u$ 权作 Cauchy，同时计入正负频率和雅可比，得
\[
 \frac{d\Pr}{dx}\le\frac{1+B(x)}{2L},\qquad
 B(x)=J^{-1}\int\operatorname{sech}^9u\cos(2xu/\pi)\,du .
\]
用 $\int_0^\infty\operatorname{sech}x\cos(2xu/\pi)\,dx=(\pi/2)\operatorname{sech}u$，Fubini 直接消掉上轮的区间求积。该恒等式可令 $y=e^{2x}$ 后用 Euler 积分和反射公式。特别
\[
 \int_0^\infty\operatorname{sech}x\,B(x)\,dx
   =\frac{\pi}{2J}\int_{\mathbb R}\operatorname{sech}^{10}u\,du
   =\frac{16384}{11025}.
\]
所以用 $\pi<355/113$ 就有
\[
 \boxed{\quad 1-q\ge\frac12-\frac{\pi/2+16384/11025}{4L}
               >\frac{392750814303}{970662608896}>0.40462.\quad}       \tag{20}
\]
故 [未调制位移行](../quarter-plane/GAP.md) 可取旧上端 .59538。分别替换此前的 .6998 和 .625。这里没有支付新位移的真实下端。该数字不用于相位波、非居中源或不同阶混合。
