# 同一无量纲张量劈裂的两个正贡献

沿用 [CUBE](CUBE.md) 的 \(SU(2)\) 基本表示和 \(\alpha=(4/\beta)^{1/3}\)。令
\[
     W(L,\beta)=L(\delta_{\rm T_2}-\delta_{\rm E}),\qquad
     a_3=A_{\rm T_2}-A_{\rm E}.
\]
在同一裸格、未改进的 Wilson 作用上有
\[
 \begin{split}
      W(L,\beta)&=\frac{a_3}{4L^2}\alpha^3
                        +\alpha^4 a_4(L)+O((1+L)^C\alpha^5),\\
      0.04409125&<\lim_{L\to\infty} a_4(L)<0.04409167 .
 \end{split}                                                         \tag{29}
\]
两种读数的符号一致。三阶来自原格的慢常边，四阶极限来自立方形状。沿可用的联合极限 \(\alpha L^2\to0\)，三阶效应占先。此式不给 \(\alpha L^2\) 大时的余项控制。

## 1　分离四次势

用 (22)，与立方及颜色旋转相容的常系数动能只能是 \(K\) 的倍数。非对易四次势 \({\cal B}_{\rm mag}\) 是三个颜色向量 \(x_i\in\mathbb R^3\) 上的实四次齐次式，逐轴反射迫使每个轴各取偶次。单向的四次不变量只有模方平方。两向各二次的不变量是 \(|x_i|^2|x_j|^2\) 和 \(\langle x_i,x_j\rangle^2\) 的线性组合，可固定 \(x_i\) 再用稳定子 \(SO(2)\) 得到。因此三项基可取
\[
  |x|^4,\qquad Q(x),\qquad U(x)=\sum_i |x_i|^4 .
\]
前两项保持整个空间旋转群。令 \(x_i=c_i n\)，\(n\) 为同一个单位李代数方向，\(Q\) 消失。常边平坦，带有非零动量的商 Hessian 频率恰为标量协变频率在三个颜色 \(0,\pm2c\) 的和，按 [第 72 轮 SECOND](../spatial-shape72/SECOND.md) 的平坦比较。由 [PERIODIC (1068)](../small-shape72/PERIODIC.md)，除以体积后的四次极限是
\[
       32A\sum_i c_i^4+32B\sum_{i<j}c_i^2c_j^2 .
\]
此处 \(A,B\) 按 [LUSCHER (1081)](../small-shape72/LUSCHER.md)。对数项在共线时为零。由此在整个慢空间
\[
 {\cal B}_{\rm mag}(x)=16B|x|^4+c_Q Q(x)+32(A-B/2)\,U(x)             \tag{30}
\]
对某个实数 \(c_Q\) 精确成立。任何余下的不变量都不能改变末项。

## 2　慢谱交叉和符号

在 (23) 中所有慢回返项均保持完整的空间旋转群，故在自旋二的五维不可约表示上为标量。唯有 (30) 的最后一项留下。缩放 \(x=2^{-1/3}Y\) 后 \(U(x)=2^{-4/3}U(Y)\)，而 \(L\kappa^4 V/\alpha^4=2^{-8/3}\)。用单位叉积模型的归一真本征态定义
\[
 \Delta U=\langle U(Y)\rangle_{\rm E}-\langle U(Y)\rangle_{\rm T_2},
 \qquad
    a_4(\infty)=-(2A-B)\,\Delta U .                                 \tag{31}
\]
[FOURTH](../small-numeric73/FOURTH.md) 给 \(5.621068<\Delta U<5.621120\)，[CERTIFICATE](../small-shape72/CERTIFICATE.md) 给 \(2A,2B\) 的有理区间。这直接给 (29)。[CUBE (15)](CUBE.md) 给三阶同号。

## 3　不需要三阶精确小数的提取

只测同一 \(\beta\) 的两个尺寸即可有
\[
    \lim \frac{4W(2L,\beta)-W(L,\beta)}{3\alpha^4}
                  =a_4(\infty),\qquad L\to\infty,\ L=\beta^{o(1)}.    \tag{32}
\]
两项各自的三阶部分可远大于分子，由尺寸因子恰好相消。由 [LOCAL](LOCAL.md) 各取两个局域词各两个格时距，即得八个精确相关的形式。
