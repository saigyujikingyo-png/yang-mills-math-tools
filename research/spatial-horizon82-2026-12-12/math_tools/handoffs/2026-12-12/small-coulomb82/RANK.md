# 奇自旋群的锐倍数，含 \(C_2\)

取 \(B_r\)，即 \(\operatorname{Spin}(2r+1),\ r\ge2\)，沿用 [VECTOR](../small-coulomb81/VECTOR.md) 的轴与角。给定一条特征检测轴，用
\[
    Q=4r-2,\quad S=cQJ_0,\quad T=cT_0,\qquad b_r=2-1/r .
\]
本页给出 [FIELD (D29)](../small-coulomb81/FIELD.md) 的平台
\[
  H(q)=\left(\frac{S-b_r qT}{2}+\epsilon_* q^2\right)_+,
              \qquad 0<q\le 2r P_0,\qquad
                 \epsilon_*\ge 1/P(L)>0 .                         \tag{E6}
\]
取足够小的 \(\epsilon_*\)，\(H\) 单调不增且顶端为零。\(q>2rP_0\) 用零权。系数 \(b_r\) 对所有秩成立，包括 \(B_2=C_2\)。在统一于长宽比的意义下不可降低。

## 1　一条三角形不等式

设 \(0\le y\le p\le\pi,\ p+y\le\pi\)。则
\[
     \Phi(p)+\Phi(y)+\Phi(p-y)
                      \ge 2\Phi((p+y)/2).                         \tag{E7}
\]
用 [CONVEX (C9)](../small-coulomb78/CONVEX.md) 逐项核对。被积函数形如
\(\log(1+A\sin^2(\theta/2)),\ A>0\)。记
\(a=\sin^2((p+y)/4)\)，\(s=\sin^2((p-y)/4)\)，则 \(0\le s\le a\le1/2\)。
前两角的正弦平方和为 \(2(a+s-2as)\)，积为 \((a-s)^2\)，第三角给 \(4s(1-s)\)。
三个因子之积减去 \((1+Aa)^2\)，线性系数为
\(2s(1-2a)+4s(1-s)\ge0\)，二次系数为
\[
      s\{s-2a+8(1-s)(a+s-2as)\}\ge s(s+2a).
\]
三次系数非负。取对数、积分、求和即证。

## 2　极小分配和壁值

置 \(k=r-1\)，取 [DELAY (E1)](DELAY.md) 的 \(D_\lambda\)。沿用
\(p=y_1\ge y_2\ge\cdots\ge y_r\ge0,\ p\le\pi\) 和 \(v_j^\pm=p\pm y_j\)。用紧参数集
\[
   0\le\lambda_j\le P_0,\qquad 2\sum_{j=1}^r\lambda_j=q,\qquad
                           \lambda_1\ge q/(2r).
\]
等额分配说明非空。定义
\[
 \begin{split}
    B(y)=2c\min_{\lambda}\left\{
      F_{\lambda_1}(p)+\sum_{j=2}^r
            \left[D_{\lambda_j}(v_j^+)+F_{\lambda_j}(v_j^-)\right]\right\},
                \qquad a_q=\min\{B,H(q)\}.
 \end{split}                                                       \tag{E8}
\]
在 \(p=\pi\) 时，两角之和为 \(2\pi\)。故 [DELAY (E2)](DELAY.md) 给
\[
 \begin{split}
 \frac{B}{2c}\ \ge\
 \min_{\lambda}\Big\{&(r-1/2)J_0-
      T_0(\lambda_1/2+\sum_{j=2}^r\lambda_j)\\
      &+\tfrac12\Delta_{\lambda_1}+
            \big(1-\tfrac{9\sqrt6}{16\sqrt{r-1}}\big)
                                 \sum_{j=2}^r\Delta_{\lambda_j}\Big\}.
 \end{split}                                                       \tag{E9}
\]
系数括号在 \(r\ge3\) 时严格正。\(r=2\) 时 \(\lambda_1\ge\lambda_2\)，故 \(\Delta_{\lambda_1}\ge\Delta_{\lambda_2}\)，而 \(9\sqrt6/16<3/2\)。因此两种情况下最后一行都至少为 \(q^2/P(L)\)。利用
\(\lambda_1/2+\sum_{j=2}^r\lambda_j\le b_r q/4\)，得 \(B\ge H(q)\)。\(Q P_0 T-S\ge1/P(L)\) 由 [FIELD (D30)](../small-coulomb81/FIELD.md) 的顶端估计，故可以选取 (E6) 所说的 \(\epsilon_*\)。相位在 \(x_1<\pi\) 和 \(x_1>\pi\) 两侧分别取 \(1,-1\)，如 [VECTOR 第 1 节](../small-coulomb81/VECTOR.md)。该壁位于整个平台中。

## 3　全部单根的费用

取 \(B>0\) 处任一极小分配，固定参数看和式的局部梯度。令
\[
  A=\Phi(p),\qquad C_j=\Phi(y_j),\quad
     E_j=\Phi(v_j^-),\qquad D_j^+=\Phi(v_j^+).
\]
记
\[
 d_j=
 \begin{cases}
   (\lambda_j-2\Phi(v_j^+/2))_+/k,&v_j^+\le\pi,\\
   0,&v_j^+>\pi .
 \end{cases}
\]
用 [VECTOR (D15)](../small-coulomb81/VECTOR.md) 的正根平方和，固定参数时
\[
 \frac m{2M}|\nabla B_\lambda|^2
   \le 2\Big\{(A-\lambda_1)_+
       +\sum_{j=2}^r[(D_j^+-\lambda_j-d_j)_+
                                  +(E_j-\lambda_j)_+]\Big\}.       \tag{E10}
\]
只需计入 \(U\) 里 \(p,v_j^\pm,y_j\) 对应的根，内部其余根保留为非负。暂除掉共同的二。证明每组都有
\[
   L_j:=\min(D_j^+,\lambda_j+d_j)
               +\min(E_j,\lambda_j)+C_j-\lambda_j
                               \ \ge\ \frac{(\lambda_j-A)_+}{k}.   \tag{E11}
\]

先设 \(v_j^+\le\pi\)。必有 \(D_j^+\ge\lambda_j+d_j\) 或 \(E_j\ge\lambda_j\)。若两式都失败，则两项原函数都为零，稍减 \(\lambda_j\) 仍为零，因为 (E1) 内开方之前的表达式在首半圈递增。腾出的参数可以加给任一值严格正的组，该组的和就严格减小。确实 \(F_\lambda,D_\lambda\) 的导数对参数单调，任何积分为正时都在一段正测集上严格下降，且该组参数小于 \(P_0\)。这是矛盾。

若 \(\lambda_j\le A\)，上述二择已给 \(L_j\ge0\)。否则 \(E_j\le A<\lambda_j\)，只可能 \(D_j^+\ge\lambda_j+d_j\)，由 (E7)
\[
      L_j=d_j+E_j+C_j
          \ge(\lambda_j-A-E_j-C_j)/k+E_j+C_j
          \ge(\lambda_j-A)/k .
\]

再设 \(v_j^+>\pi\)。若 \(D_j^+\ge\lambda_j\)，则
\[
   C_j\ge P_0\sin^2(y_j/2)
           \ge P_0\cos^2(p/2)\ge P_0-A
\]
已经足够。若 \(D_j^+<\lambda_j\)，由 \(y_j>\pi-p\) 得
\[
   D_j^++C_j\ge P_0\{1-\cos(p/2)\cos(p/2+y_j)\}
                        \ge P_0(1+\cos^2(p/2))\ge2P_0-A .
\]
这同样给 \(L_j\ge P_0-A\)。由此证明 (E11)。

若 \(\lambda_1>A\)，必有 \(\lambda_1=q/(2r)\)，否则可减 \(\lambda_1\) 而不改第一项，给活跃组增加参数。此时
\[
     \sum_{j=2}^r L_j\ge
           \frac1{r-1}\sum_{j=2}^r(\lambda_j-A)=\lambda_1-A.
\]
故在 (E10) 中从 \(U\) 里至少能留下 \(2\sum\lambda_j=q\)。按 [PRICE 第 3 节](../small-coulomb81/PRICE.md) 取极小和截平，有
\[
          \frac m{2M}(\operatorname{lip}a_q)^2\le U-q
                       \quad\text{在 } a_q>0 \text{ 上}.          \tag{E12}
\]
平台内部亦有 \(U\ge q\)。这就证明了 (E6) 所需的全部 [PRICE (D3)](../small-coulomb81/PRICE.md) 条件。

## 4　回到真迹

由 [FIELD (D31)–(D36)](../small-coulomb81/FIELD.md)、[LEVEL (D41)–(D49)](../small-coulomb81/LEVEL.md)、[DIRECTION (D50)–(D52)](../small-coulomb81/DIRECTION.md)，高能严格余量仍为 \(w^2/P\)，低激发仍有 \(c\kappa T_{\rm req}\) 的余量。在原来的 \(4\le L_i\le h^{-o(1)}\) 和步数至多为 \(1/h\) 的固定多项式的窗内，得到
\[
 \boxed{\quad
     nh\ \ge\ (2-1/r)T_{\rm req}
       \quad\Longrightarrow\quad
        Z_\chi(B_h)/Z_0(B_h)=n\delta_\chi(1+O_D(h^D))
                                  \quad\text{对每个 }D>0 .
 \quad}                                                           \tag{E13}
\]
此处 \(T_{\rm req}\) 正是最长被检测轴的原格直路时间，\(h=\beta^{-1/2}\)，\(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\) 按物理首值取，末缝用 [TWIST (12)](../spatial-clock77/TWIST.md) 的非负权。低秩同构 \(C_2=B_2\) 使用相同的固定表示和度量，不改变单色格势或直路时间。

反向由 [STATIC (B38),(B47)](../small-coulomb80/STATIC.md) 的 \(m\times4\times4\) 长轴静止轨道，令 \(m\to\infty\) 时
\(S/(T\,2r\Phi(\pi))\to 2-1/r\)。任意更小常数在某个固定盒上都给出严格的领先作用亏损，故不能在所有空间上统一替代 (E13) 的倍数。对固定长宽比 (E13) 是充分时间。
