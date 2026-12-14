# 一个盒的阈值决定所有有界长宽比的阈值

使用 [UNIFORM](UNIFORM.md) 的假设及其 \(k_0,\lambda_*\)，只在同一张表中论证。
令
\[
      d(\mathbf X)=E_{k_0+1}(\mathbf X),\qquad
      H(s;\mathbf X)=\sum_{i>k_0}e^{-sE_i(\mathbf X)} .
\]
对任意固定 \(C\ge1\)，在 \(R\le X_i\le CR\) 上一致有
\[
 \boxed{\quad
       d(\mathbf X)=\lambda_*+O_C(\log R/R)
       \quad(0<\lambda_*<\infty).\quad}                         \tag{T1}
\]
若 \(\lambda_*=\infty\)，则有一致趋于无穷，未给出增长速率。
关键是把一只盒的尾和向大、向小同时传递。每次只动一根轴。

## 一　半时长和整时长

任取 \(D\ge2\)。存在 \(c>0\) 及 \(\delta_0>0\)，对每个固定的
\(0<\delta\le\delta_0\)，取 \(s=\delta R\)。当
\(\mathbf X,\mathbf Y\in[R,DR]^3\) 时
\[
       H(s;\mathbf Y)\le C_\delta[H(s;\mathbf X)+e^{-cR}].        \tag{T2}
\]
其中 \(c\) 可在选 \(\delta\) **之前**固定。常数也可依赖表及 \(D\)。

先只把 \(x\) 改成 \(x'\)，另两边 \(y,z\) 固定。
[RATES (R1)](RATES.md) 或 [PLATEAU (61)](../physical-scale88/PLATEAU.md)
在全部空间边属于 \([R/2,DR]\) 时给
\[
             Z(s;\mathbf X)=k_0+H(s;\mathbf X)+O_\delta(e^{-cR}).
\]
这里 \(s\le R\)，\(H(s)\) 有界，由 [PLATEAU (62)](../physical-scale88/PLATEAU.md)
亦可直接得到。上述绝对误差的指数取决于空间三边，故可独立于 \(\delta\)。

用 \(x/2\) 作为时间，空间换成 \((s,y,z)\)，记
\[
             w_i=\exp\{(x/2)[B(s,y,z)-E_i(s,y,z)]\}.
\]
对 \(u=x/2,x,x'\)，三份尾和
\(\sum_{i>k_0}w_i^{2u/x}\) 都是 \(O_\delta(e^{-cR})\)。
事实上令 \(0<\beta<\lambda_*\)，由 [UNIFORM (U3)](UNIFORM.md)，
在每根空间边最终充分大时 \(d\ge\beta\)，与长宽比无关。
取 \(R/4\) 的有界短迹后，余下至少 \(R/4\) 支付尾和。
换轴后的 \(R B(s,y,z)\) 只需有界，在固定 \(\delta\) 下由 (61)
最终趋于零。可以取 \(c\le\beta/4\)，再与换轴前的误差指数取小。

于是 \(\epsilon=H(s;x,y,z)+O_\delta(e^{-cR})\) 取足够大的正误差后，
\[
      \sum_{i\le k_0}w_i^2\le k_0+\epsilon,\qquad
      \sum_{i\le k_0}w_i\ge k_0-\epsilon .
\]
第二个不等式只用了 \(H(s;x/2,y,z)\ge0\)。
得
\[
      \sum_{i\le k_0}(w_i-1)^2\le3\epsilon,\qquad
      -\epsilon\le\sum_{i\le k_0}(w_i-1)\le\epsilon/2 .
\]
因 \(\epsilon\to0\)，每个 \(w_i\in[1/2,3/2]\)。
以 \(p=2x'/x\in[2/D,2D]\) 在一处展开 \(w_i^p\) 至一次，
二阶导数在上述范围一致有界，故
\(\sum_{i\le k_0}w_i^p=k_0+O_D(\epsilon)\)。
再加尾和、换回 \(s\) 时间，就得 (T2) 的一轴版。共做三步即可。
这里不同能级的表示重数均按真实整数展开。若用非整数质量，前 \(k_0\)
项与常数 \(k_0\) 的比较不再自动成立。

## 二　从热尾到单项

取 \(D=2C\)，固定一数 \(L>\lambda_*+1\)，再固定
\(0<\delta\le\delta_0\) 使 \(c>\delta L\)。用 (62)
在 \(s_0=A_D\log R\) 处的有界迹，(T2) 给任意两盒
\[
  e^{-s d(\mathbf Y)}
    \le C_\delta\left[e^{-(s-s_0)d(\mathbf X)}+e^{-cR}\right].
\]
所以
\[
      d(\mathbf Y)\ge
        \min\{d(\mathbf X),L\}-C'_\delta \log R/R.                \tag{T3}
\]
这也包括 \(d(\mathbf X)=\infty\) 的情形。

给定 \(R\) 及任意一只 \(\mathbf X\in[R,CR]^3\)，沿
\(\mathbf X_j=2^j\mathbf X\) 用 (T3)。令 \(d_L=\min(d,L)\)，
交换两盒后可取绝对差，
\[
       |d_L(\mathbf X_{j+1})-d_L(\mathbf X_j)|
                \le C'_\delta \log(2^jR)/(2^jR).
\]
所以沿射线有极限，偏差为 \(O_C(\log R/R)\)。两条射线取可比的倍距，
再次用 (T3) 得同一极限。相邻倍距间的任意实尺度也一样。
[UNIFORM (U3)](UNIFORM.md) 在 \(C\ge8\) 的情形确定这个极限就是
\(\lambda_*\)，小于 \(L\)，故最终可撤去截断。这证明 (T1)。

全篇只涉及一张实形状表。若同一物理提取另有不同的聚点，
本证明没有先验断言各个 \(\lambda_*\) 必相同。
