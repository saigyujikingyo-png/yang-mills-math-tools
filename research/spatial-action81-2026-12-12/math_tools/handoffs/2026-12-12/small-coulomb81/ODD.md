# 奇正交单连通群的改进倍数

只在本页令 \(G=\operatorname{Spin}(2r+1),\ r\ge2\)。在 [PRICE (D3)](PRICE.md) 中可以把时间倍数二取为
\[
      R=\max(5,r),\qquad b_r=2-1/R .
\]
即在 \(0<q<S/(b_r T)\) 上取 \(H_q=(S-b_r qT)/2\)，其余各条完全不变。这个群只有一个非单位中心元。

## 1　一份保留给单根的费用

在 [VECTOR (D13)](VECTOR.md) 的 \(B_r\) 最小值中增加约束
\[
                     \lambda_1\ge q/(2R).                          \tag{D19}
\]
总约束仍为 \(2\sum_{j=1}^r\lambda_j=q\)，且 \(0\le\lambda_j\le P_0\)。因为
\(q/(2P_0)<(2r-1)/b_r\le r\)，新约束集非空，可取等额分配。将 \(H_v\) 换为本页 \(H_q\)。在 \(p=\pi\) 时，由单项只取半圈原函数，得到改进的 (D14)
\[
   B_v(y)\ \ge\ S/2-T\Big(\lambda_1+2\sum_{j\ge2}\lambda_j\Big)
                         \ \ge\ S/2-b_r q T/2 .                    \tag{D20}
\]
在 \(B_v>0\) 时，(D6) 对所有 \(j\ge2\) 保持成立。确实若能从某个这样的组移出参数，增加到活跃的组不会违反 (D19)。所以除单根以外，(D15)–(D16) 的费用全已支付。单根若有 \(\lambda_1>\Phi(p)\)，则必有 \(\lambda_1=q/(2R)\)，否则也可减掉一点并移给活跃组。

## 2　从长根和内部短根回收

用每组正根的计数，暂不乘两份。设 \(A=\Phi(p)\)。证明每个 \(j\ge2\) 在支付 \(\lambda_j\) 后，尚有
\[
  \begin{split}
   L_j={}&\min\{\lambda_j,\Phi(p+y_j)\}
                  +\min\{\lambda_j,\Phi(p-y_j)\}
                           +\Phi(y_j)-\lambda_j\\
     &\hspace{30mm}\ge(\lambda_j-A)_+/4 .
  \end{split}                                                       \tag{D21}
\]
左端非负已由 VECTOR 得到。只须考虑 \(\lambda_j>A\)，此时 \(\Phi(p-y_j)\le A\)。

若 \(p+y_j\le\pi\)，则 \(\lambda_j\le\Phi(p+y_j)\) 由 (D6)。置
\(b=\sqrt{\Phi(y_j)},\ d=\sqrt{\Phi(p-y_j)}\)。由 [SHAPE (P3)](../small-coulomb76/SHAPE.md)，\(\sqrt{\Phi}\) 满足圆上的三角不等式，因为它等于一列按正权缩放的 \(e^{\mathrm i n t}-1\) 的 \(\ell^2\) 范数。故
\[
   \lambda_j-A\le(\sqrt A+b)^2-A
      \le 3b^2+2bd \le4(b^2+d^2)=4L_j .
\]
若 \(p+y_j>\pi\)，则 \(\pi-p\le y_j\le p\)。用 (D2) 得
\[
  \frac{\Phi(p+y_j)+\Phi(y_j)}{P_0}
    \ge 1-\cos(p/2)\cos(p/2+y_j)
    \ge 1+\cos^2(p/2)\ge 2-A/P_0.
\]
若 \(\Phi(p+y_j)<\lambda_j\)，此式给 \(L_j\ge P_0-A\)。若 \(\Phi(p+y_j)\ge\lambda_j\)，则
\(\Phi(y_j)\ge P_0\sin^2(y_j/2)\ge P_0\cos^2(p/2)\ge P_0-A\)，所得界相同。这证明 (D21)。

在单根需要补足时，\(\sum_{j\ge2}\lambda_j=(R-1)\lambda_1\)。由 (D21)，
\[
     4\sum_{j\ge2} L_j\ge (R-1)\lambda_1-(r-1)A
                                    \ge 4(\lambda_1-A).
\]
末式用 \(R\ge r,\ R\ge5,\ \lambda_1>A\)。因此整表的正根恰能支付总额 \(q/2\)，负根再给一份。于是 (D3) 的斜率界及 \(U\ge q\) 在新平台上也成立。

## 3　极限中需要的倍数

对每个固定 \(r\ge5\)，这个倍数在统一于长宽比的意义下已达最小。确实 [第 80 轮 STATIC (B38),(B44),(B47)](../small-coulomb80/STATIC.md) 给出空间 \((m,4,4)\)、只检测第一轴、\(g\) 的角均为 \(\pi\) 时
\[
       \lim_{m\to\infty}\frac{S}{T U(g)}
                   =\frac{4r-2}{2r}=2-\frac1r=b_r .                \tag{D22}
\]
对任意 \(0<b'<b_r\)，先选充分大的固定 \(m\)，使 \(S>b'T U(g)\)。然后令 \(h\downarrow0,\ nh\to b'T\)。则
\[
 \liminf h\log\frac{Z_\chi(B_h)/Z_0(B_h)}{n\delta_\chi}
       \ge S-b'T U(g)>0.
\]
这里 \(\delta_\chi\) 是物理特征分裂，最后一步使用 [RETURN (A27)](../small-coulomb79/RETURN.md)。故更小的固定倍数不能对所有空间给读出结论。对应的充分性见 [LEVEL](LEVEL.md)，保留一个下降到零的相对裕量。对 \(2\le r<5\)，本证明的充分倍数是 \(9/5\)，下例只迫使它至少为 \(2-1/r\)。
