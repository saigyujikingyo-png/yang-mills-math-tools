# 固定时间圆上不需要宽保护带的双方向下界

普通各向同性四维 SU(2) Wilson，\(\beta\ge2\)，所有空间周期偶且至少四。取时间周期 \(8n,\ n\ge1\)。\(F=(p_{yz}-\tau_y^2p_{yz})/2\)，p 是方环半迹，置于同一空间点和时刻 n、2n。U 为 x 方向任意非恒等整数平移。记
\[
 f=(I-U)F/\sqrt2,\qquad v_i=E[f(0)f(i)],\quad c_i=E[F(0)F(i)].
\]
在原时间反射分母下，位移损失 A、分母 D 及两个端点试词 \(Z=(f(0),f(4n))\) 的 K,L 为
\[
 A=\begin{pmatrix}v_{2n}&v_{3n}\\v_{3n}&v_{4n}\end{pmatrix},\quad
 D=\begin{pmatrix}c_{2n}&c_{3n}\\c_{3n}&c_{4n}\end{pmatrix},\quad
 K=\begin{pmatrix}v_0&v_{4n}\\v_{4n}&v_0\end{pmatrix},\quad
 L=\begin{pmatrix}v_n&v_{2n}\\v_{3n}&v_{2n}\end{pmatrix}.
\]
时间反向热跃迁全部保留。得到
\[
 \boxed{\quad A\succeq L^*K^\dagger L\succeq
          \frac{2870^{-4n}}{451^2}\,D,\qquad D\succ0 .\quad}         \tag{4}
\]
常数适用于所有这些空间体积和耦合。它随 n 衰减。本结论不对单张近片的新增预测 V 定号。

## 一　用相邻两片的私有边控制反差

设 \(B=25/(8\beta^2),\ \gamma=1/(72\beta^2)\)。按[删面比较与单边方差](../face-polynomial/WILSON.md)，\(c_0\le B\)。沿 x 的正转移给 \(E[F\,UF]\ge0\)，所以 \(v_0\le B\)，\(K,D\preceq 2B I\)。单个半迹在给定其余边时，沿其私有边的条件方差至少 \(1/(36\beta^2)\)。

在 x 标号 0 和 k 两个位置及 t=0,1 两个时刻，共有八个面。每面选择 y 边，将它在 z 上的偏移取为 \(x+t\bmod 2\)。同一 x,t 的两根边沿其自身方向相隔 2，不能共面。x 或 t 邻接时所选边还在 z 上相差一；x、t 同时改变已有两处差异。x 环绕时偶周期保证奇偶相反。所选八边互不共作用面，给定其余原边后联合热浴为乘积。每个系数平方为 1/8，故
\[
 2(v_0-v_1)=E(f(0)-f(1))^2\ge1/(36\beta^2),\qquad v_0-v_1\ge\gamma .
\]
此处同抽两张片，不损失因子二。四面不共边，用[带规范投影的一步逆算子](../../../../scalar/shear_charged_inverse.md)及[径向修正](../face-polynomial/WILSON.md)，每个半迹的成本至多 \(319/(4\beta^2)\)，于是
\(v_{-1}-v_1\le319/(8\beta^2)\)。负一步按同一热跃迁向后延拓。

## 二　同一反差同时给出两把尺规

对正反配对测度，令
\[
  v_j=\int(x^j+x^{8n-j})d\nu,\quad
  d\mu=(1-x)(1-x^{8n-1})d\nu,\quad 0<x\le1 .
\]
简并项可按半权置于 1。则 \(\mu\) 质量至少 \(\gamma\)。又
\[
 \int (1+x^{-1})\,d\mu
 \le\int (x^{-1}-x)(1-x^{8n})d\nu=v_{-1}-v_1\le2871\gamma .
\]
故对任意整数 j≥1，由 Jensen，
\(\int x^j d\mu\ge\gamma\,2870^{-j}\)。
特别地
\[
 v_{2n}\ge \gamma\,2870^{-2n},\qquad
 v_n-v_{3n}=\int x^n(1-x^{2n})(1-x^{4n})d\nu
          \ge \gamma\,2870^{-n}.
\]
后一式用 \(\sum_{i=0}^{2n-1}x^i\ge1+x^{4n}\)。令 \(u=v_{2n},\ c=v_{3n}\le u,\ \delta=v_n-v_{3n},\ r=2870^{-n}\)。逆矩阵的 Frobenius 范数给
\[
 \sigma_{\min}(L)^{-2}\le
 \frac{(\delta+c)^2+2u^2+c^2}{(u\delta)^2}
 \le u^{-2}+2/(u\delta)+4/\delta^2
 \le (1+2r+4r^2)/(\gamma r^2)^2 .
\]
取可行矩阵 \(X=L/(2B)\)，[式 (1)](ODD.md)右端至少是 \(L^*L/(2B)\)。结合 \(D\preceq2BI\) 及
\( (2B/\gamma)\sqrt{1+2r+4r^2}\le 450\sqrt{1+2/2870+4/2870^2}<451\)
即得 (4)。D 若有零方向，对应的 m 也为零，平移后仍为零，这与 L 可逆矛盾。这里 X 是理论总体构造，另有完全冻结系数的[实格试验](MEASURE.md)。

## 三　何处用了热圆

对于固定 n 把时间周长改为很大的偶数，第二把端点试词在另一张片上。它的响应会变化。本证明确实用到了时刻 \(2n\) 距两端等远和周长 \(8n\)。若在时间真空只剩一把同位近片词，它的线性响应只有一行，不能覆盖两个独立方向。定理给的是有限格空间差的相对信号，不能在 \(n\to\infty\) 或重整化源上当作正的统一下端。
