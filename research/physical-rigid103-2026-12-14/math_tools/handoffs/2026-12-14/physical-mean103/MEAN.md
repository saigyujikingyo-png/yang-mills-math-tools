# 平滑均值的对偶三角估计

圆取概率测度，实线核用 Lebesgue 测度并卷积周期提升。设有限非空
\(E=-E\subset\mathbb Z\setminus\{0\}\)，
\(F=\sum_{m\in E}e^{imx}\)，\(n=|E|\)，\(K=-\min F\)，\(g=K+F\ge0\)，\(D=K(K-1)\)。
非负函数的 Fourier 系数模至多为均值，故 \(K\ge1\)。以下独立推导
\[
                     n\le204K^2(K-1).                                      \tag{1}
\]
若 \(E\) 由 \(N\) 个互异正整数及其负数组成，则 \(n=2N\)，\(K\) 是余弦和深度的两倍。因此该深度严格大于 \(N^{1/3}/10\)。

## 1　先做三角式的对偶

令 \(Q=Q_s=(1-s^2\partial_x^2)^{-1}\)，尺度 \(s>0\)。记
\[
 U=Qg,\quad W=QU,\quad B=s\partial_x W,\quad R=W+D .
\]
核 \(q_s(y)=e^{-|y|/s}/(2s)\) 严格正，故 \(U,W,R>0\)。Fourier 系数逐项给
\[
 U*U=R,\qquad \widehat U(m)=(1+s^2m^2)^{-1}\quad(m\in E).
\]
这里星号是圆卷积。对任意实奇函数 \(\phi\) 令 \(A=U\phi\)。在 \(x+y+z=0\) 上用概率 Haar 测度积分
\(U(x)U(y)U(z)(\phi(x)+\phi(y)+\phi(z))^2\)。
三个平方项积分均为 \(\int UR\phi^2\)，六个交叉项各为
\(-\langle A,U*A\rangle\)，负号来自奇性。故
\[
                  2\langle A,U*A\rangle\le\int UR\phi^2 .
\]
因 \(B\) 的频率包含于 \(E\)，Parseval 和 Cauchy 给
\[
 |\langle A,B\rangle|^2
 \le \langle A,U*A\rangle\,\big(\|B\|_2^2+\|s B'\|_2^2\big).
\]
取 \(\phi=B/R\)，则 \(\langle A,B\rangle=\int UB^2/R=:X_s\ge0\)。
于是
\[
                 2X_s\le I_s+L_s,\qquad I_s=\int B^2,\quad L_s=\int(sB')^2.       \tag{2}
\]
当 \(X_s=0\) 时无需除法。这一步使用平滑后的谱权重，完全没有对截断后的乘子作不变性假设。

## 2　两个单尺度恒等式

记 \(P_s=\int DB^2/R,\ J_s=\int B^4/R^2\)。
因为 \(U=W-sB'\) 且 \(sR'=B\)，周期分部积分得
\[
                   X_s=I_s-P_s-\tfrac13 J_s .                                    \tag{3}
\]
实线核 \(q_s*q_s=(1+|y|/s)q_s/2\) 的导数乘 \(s\) 后的绝对值恰为
\((|y|/s)q_s/2\)。对非负 \(g\) 卷积给
\[
             |B|\le W-U/2,\qquad (B/R)^2\le |B|/R\le 1-D/R-U/(2R).
\]
乘 \(B^2\) 积分有 \(J_s\le I_s-P_s-X_s/2\)。
消去 \(J_s\) 得 \(X_s\ge 4(I_s-P_s)/5\)。

以下不带下标的 \(I,L,P\) 表示用 \(ds/s\) 的全尺度积分。对每个非零频率令 \(r=s|m|\)，
\[
  I=n\int_0^\infty \frac{r\,dr}{(1+r^2)^4}=\frac n6,\qquad
  L=n\int_0^\infty \frac{r^3\,dr}{(1+r^2)^4}=\frac n{12}.
\]
由 (2) 得
\[
                 \frac85(I-P)\le\frac32 I,\qquad P\ge I/16.                       \tag{4}
\]
这也排除了 \(D=0\)。

## 3　尺度导数给出无对数的上端

对任意非负连续函数 \(h\) 取 \(\Phi''=h,\ \Phi(0)=\Phi'(0)=0\)。
积分分部、\(\Phi'\) 递增和 \(s\partial_s U=2(W-U)\) 给
\[
 \int h(W)B^2
 =\int (U-W)\Phi'(W)
 \le\int (U-W)\Phi'(U)
 =-\tfrac12 s\partial_s\int\Phi(U).
\]
沿尺度积分时两端分别为 \(g,K\)，在有限 Fourier 情形均一致收敛。于是
\[
 \int_0^\infty\!\int h(W)B^2\,\frac{ds}{s}
 \le\frac12\big(\int\Phi(g)-\Phi(K)\big)
 \le\frac K2\int_0^\infty h(w)\,dw .                                              \tag{5}
\]
取 \(0<\epsilon<1/16,\ h(w)=(D/(w+D)-\epsilon)_+\)。
其积分为 \(D(\log(1/\epsilon)-1+\epsilon)\)。由 (4) 和 (5)
\[
        n\le \frac{3\big(\log(1/\epsilon)-1+\epsilon\big)}{1/16-\epsilon} KD .
\]
取 \(\epsilon=1/64\)，系数为 \(384\log2-63<204\)，证毕。

本页只用原幂等 Fourier 频集和双边指数核。与 [CUBE](../physical-idemaudit103/CUBE.md)、[PAIR](../physical-wavelet103/PAIR.md) 相同的是正三角权和指数均值。本页在平滑后使用一次正二次型的对偶，避开了支撑集重叠、弱型和截断步骤。式 (5) 可单独用于非负输入。这里没有推出大于 \(1/3\) 的一般幂次，也没有作外部优先权判断。
